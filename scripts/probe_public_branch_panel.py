"""Private CLI experiment: rerank only existing audited public-grid attempts."""

import argparse
import csv
import functools
import json
import math
import os
import subprocess
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.SeqUtils import seq1
from openmm.app import ForceField, PDBFile
from scripts.chemical_reconstruction_geometry_comparison import audit
from scripts.chemical_reconstruction_trp_packing import contact_terms
from scripts.probe_branch_contact_selection import ARCHIVE
from scripts.probe_branch_donor_agreement import ROOT, save, sha
from scripts.research_dunbrack_prior import FLAGS, REVISION

from dvbfixer.diagnose.geometry import VDW_RADII_ANGSTROM, signed_dihedral_degrees
from dvbfixer.ffutils.dat import DatRecord


def records(data):
    return [l for l in data.splitlines(True) if l.startswith((b"ATOM  ", b"HETATM"))]


def key(l):
    return (
        l[21:22].decode().strip(),
        l[22:26].decode().strip(),
        l[26:27].decode().strip(),
        l[12:16].decode().strip(),
    )


def xyz(l):
    return tuple(float(l[i : i + 8]) for i in (30, 38, 46))


def chains(data):
    result = {}
    for l in records(data):
        if l.startswith(b"ATOM"):
            result.setdefault(key(l)[0], {})[key(l)[:3]] = seq1(l[17:20].decode().title())
    return ["".join(s.values()) for s in result.values()]


def selector(request, result, identity, name, mask):
    spec = json.loads(Path(os.environ["BRANCH_CASE"]).read_bytes())
    if [identity.chain_id, identity.sequence_number, identity.insertion_code] != spec[
        "site"
    ] or name != spec["res"]:
        return result.selected_index
    tip = "CG1" if name == "VAL" else "OG1"
    if set(mask) != {tip, "CG2"}:
        raise ValueError("unexpected experimental target inventory")
    fixed = {
        o.identity.name: o.position
        for o in request.observations
        if o.identity.component == identity
    }
    ranks = spec["family_order"]
    cloud = [
        l
        for l in records(Path(spec["input"]).read_bytes())
        if key(l)[:3] != tuple(spec["site"])
        and (
            l.startswith(b"ATOM")
            or (l[17:20] == b"HOH" and not l[16:17].strip() and float(l[54:60]) == 1)
        )
        and l[76:78].strip().decode() in VDW_RADII_ANGSTROM
        and l[76:78].strip() != b"H"
    ]
    positions = np.array([xyz(l) for l in cloud])
    radii = np.array([VDW_RADII_ANGSTROM[l[76:78].strip().decode()] for l in cloud])
    choices = []
    for attempt in result.attempts:
        if not attempt.selectable:
            continue
        pts = {a.identity.name: a.position for a in attempt.rounded.additions}
        chi = signed_dihedral_degrees(fixed["N"], fixed["CA"], fixed["CB"], pts[tip])
        center = min((-60, 60, 180), key=lambda c: abs((chi - c + 180) % 360 - 180))
        wet = sum(
            contact_terms(
                (VDW_RADII_ANGSTROM[n[0]] + radii) / np.linalg.norm(positions - p, axis=1)
            )[0]
            for n, p in pts.items()
        )
        sterics = attempt.rounded_sterics
        choices.append(
            (
                ranks.index(center),
                sterics.sum_squared_overlap_angstrom2,
                sterics.worst_overlap_angstrom,
                attempt.index,
                wet,
                center,
            )
        )
    (base,) = [c for c in choices if c[3] == result.selected_index]
    arm = os.environ["BRANCH_ARM"]
    best = base if arm == "axis" else min(choices)
    save(
        Path(spec["input"]).parent / arm / "selection.json",
        dict(
            attempts=len(result.attempts),
            candidates=len(choices),
            families=len({c[-1] for c in choices}),
            switched=best[-1] != base[-1],
            wet_disagrees=best[-1] != base[-1] and best[-2] > base[-2] + 1e-10,
            old_index=base[3],
            new_index=best[3],
        ),
    )
    return best[3]


def research_entry():
    from scripts import chemical_reconstruction_sidechain_only as side
    from scripts.reconstruct_missing_atoms import main as driver

    axis_site = None
    if os.environ["BRANCH_ARM"] in ("axis", "axis-prior"):
        axis_site = tuple(json.loads(Path(os.environ["BRANCH_CASE"]).read_bytes())["site"])
    side.sidechain_site = functools.partial(
        side.sidechain_site, research_selector=selector, research_axis_site=axis_site, fixed_cb_axis=axis_site is not None
    )
    sys.exit(driver())


def enroll(out, additional_sites):
    previous = set()
    for path in [
        ROOT / "tmp/branch-backbone-03/enrollment.json",
        *sorted((ROOT / "tmp/branch-contact-selection-01").glob("*/plan.json")),
    ]:
        previous.update(ROOT / c["original"] for c in json.loads(path.read_bytes()))
    previous.update(
        ROOT / p
        for p in (
            "tests/fixtures/regressions/1FR2.pdb",
            "tests/fixtures/regressions/1EMV.pdb",
            "tests/fixtures/protein_context/1UBQ.pdb",
            "tests/fixtures/protein_context/1TIM.pdb",
            "tests/fixtures/protein_context/1A3N.pdb",
        )
    )
    refs = {p.stem: chains(p.read_bytes()) for p in previous}
    al = PairwiseAligner(
        mode="local",
        substitution_matrix=substitution_matrices.load("BLOSUM62"),
        open_gap_score=-10,
        extend_gap_score=-1,
    )
    cases, queries, exclusions = [], [], []
    for id in (
        "1RIS",
        "1ROP",
        "2RN2",
        "1PYP",
        "1B0O",
        "1TRI",
        "3CHY",
        "1ACF",
        "1KTE",
        "1WIT",
        "1EGL",
    ):
        sub = (
            "phenyl-naming-sources-01"
            if id in {"1RIS", "1ROP", "2RN2"}
            else "pose-alternatives-sources-01"
        )
        path = ARCHIVE / sub / (id + ".pdb")
        if id in {"3CHY", "1ACF", "1KTE", "1WIT", "1EGL"}:
            path = ROOT / "tmp/public-branch-supplement" / (id + ".pdb")
        raw = path.read_bytes()
        seqs = chains(raw)
        matches = []
        for ref, seq_list in refs.items():
            for x in seqs:
                for y in seq_list:
                    hits = al.align(x, y)
                    if hits.score <= 0:
                        continue
                    hit = hits[0]
                    aligned = sum(b - a for a, b in hit.aligned[0])
                    if (
                        aligned >= 0.70 * min(len(x), len(y))
                        and hit.counts().identities >= 0.30 * aligned
                    ):
                        matches.append(ref)
        if matches:
            exclusions.append(dict(id=id, close_to=sorted(set(matches))))
            continue
        refs[id] = seqs
        atoms = [l for l in records(raw) if l.startswith(b"ATOM")]
        groups = {}
        for l in atoms:
            groups.setdefault(key(l)[:3], []).append(l)
        sites = list(groups)
        for res, tip in (("VAL", "CG1"), ("THR", "OG1")):
            eligible = 0
            for i, site in enumerate(sites[1:-1], 1):
                group = groups[site]
                if group[0][17:20].decode() != res or not all(
                    not l[16:17].strip() and float(l[54:60]) == 1 for l in group
                ):
                    continue
                names = {key(l)[3]: xyz(l) for l in group}
                if (
                    not {"N", "CA", "C", "CB", tip, "CG2"} <= names.keys()
                    or not sites[i - 1][0] == site[0] == sites[i + 1][0]
                ):
                    continue
                pre = {key(l)[3]: xyz(l) for l in groups[sites[i - 1]]}
                post = {key(l)[3]: xyz(l) for l in groups[sites[i + 1]]}
                if (
                    "C" not in pre
                    or "N" not in post
                    or not all(
                        1 <= d <= 1.8
                        for d in (math.dist(pre["C"], names["N"]), math.dist(names["C"], post["N"]))
                    )
                ):
                    continue
                eligible += 1
                if additional_sites and eligible == 1:
                    continue
                label = f"{id}-{res}-{site[0]}{site[1]}{site[2]}"
                folder = out / label
                folder.mkdir()
                inp = folder / "input.pdb"
                masked = b"".join(
                    l
                    for l in raw.splitlines(True)
                    if not (
                        l.startswith((b"ATOM  ", b"ANISOU"))
                        and key(l)[:3] == site
                        and key(l)[3] in {tip, "CG2"}
                    )
                )
                inp.write_bytes(masked)
                cases.append(
                    dict(
                        label=label,
                        res=res,
                        site=site,
                        tip=tip,
                        input=str(inp),
                        original=str(path),
                        original_sha=sha(raw),
                        source_sha=sha(masked),
                    )
                )
                phi = signed_dihedral_degrees(pre["C"], names["N"], names["CA"], names["C"])
                psi = signed_dihedral_degrees(names["N"], names["CA"], names["C"], post["N"])
                queries.append(
                    dict(
                        id=label,
                        group="new",
                        status="query_ready",
                        residue_name=res,
                        phi_degrees=phi,
                        psi_degrees=psi,
                        candidates=[
                            dict(index=j, chi_degrees=c, common_accepted=True)
                            for j, c in enumerate((-60, 60, 180))
                        ],
                    )
                )
                if not additional_sites or eligible == 3:
                    break
    save(out / "exclusions.json", exclusions)
    save(out / "enrollment.json", cases)
    return cases, queries


def execute(spec):
    c, arm, overlay = spec
    inp = Path(c["input"])
    folder = inp.parent / arm
    folder.mkdir()
    path = folder / "prepared.pdb"
    cmd = [
        str(Path(sys.executable).with_name("dvbfixer")),
        "prepare",
        str(inp),
        "-o",
        str(path),
        "--backend",
        "legacy" if arm == "legacy" else "chemical-reconstruction",
        "--atom-naming",
        "standard",
        "--keep-water",
    ]
    if arm != "legacy":
        cmd += ["--clean-conect", "--observed-fragments"]
        if c["label"].startswith(("1TRI", "3CHY")):
            cmd += ["--sulfate-prmtop", str(ARCHIVE / "sulfate-param-02/SO4_mol.prmtop")]
        if c["label"].startswith("1B0O"):
            cif = ARCHIVE / "real-complex-prepare-01/ccd/PLM.cif"
            cmd += ["--ccd", "PLM", str(cif), sha(cif.read_bytes())]
    env = os.environ | dict(
        DVBFIXER_RECONSTRUCTION_ROOT=str(
            overlay if arm in ("prior", "axis", "axis-prior") else ROOT
        ),
        BRANCH_ARM=arm,
        BRANCH_CASE=str(inp.parent / "case.json"),
    )
    with (folder / "run.log").open("w") as log:
        result = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, env=env)
    save(folder / "execution.json", dict(command=cmd, rc=result.returncode))


def assess(c, arm):
    inp = Path(c["input"])
    folder = inp.parent / arm
    path = folder / "prepared.pdb"
    src = inp.read_bytes()
    orig = Path(c["original"]).read_bytes()
    assert sha(src) == c["source_sha"] and sha(orig) == c["original_sha"]
    row = dict(
        case=c["label"], arm=arm, published=path.is_file() and path.with_suffix(".dat").is_file()
    )
    if not row["published"]:
        row["reason"] = (folder / "run.log").read_text().strip().splitlines()[-1]
        heavy = list(folder.glob("*.reconstruction-*/run/heavy-stage/checkpoint/output.pdb"))
        if not heavy:
            return row
        (path,) = heavy
    site = tuple(c["site"])
    targets = [(*site, n) for n in (c["tip"], "CG2")]
    data = path.read_bytes()
    before = records(src)
    after = records(data)
    row["source_lines_preserved"] = not (Counter(before) - Counter(after))
    added = {key(l) for l in after} - {key(l) for l in before}
    dat = DatRecord.load(path.with_suffix(".dat"))
    row["dat_exact"] = dat.added_keys() == added
    row["targets_owned"] = set(targets) <= dat.added_keys()
    coordinates = {key(l): xyz(l) for l in after}
    truth = {key(l): xyz(l) for l in records(orig)}
    row["restored"] = all(k in coordinates for k in targets)
    if row["restored"]:

        def rmsd(keys):
            return math.sqrt(
                sum(
                    math.dist(coordinates[k], truth[t]) ** 2
                    for k, t in zip(targets, keys, strict=True)
                )
                / 2
            )

        row["rmsd"] = rmsd(targets)
        if c["res"] == "VAL":
            row["symmetric"] = min(row["rmsd"], rmsd(reversed(targets)))
        row["local"] = audit(
            str(path), c["res"], c["res"], site, {k[-1]: coordinates[k] for k in targets}
        )
    if row["published"]:
        try:
            ff = ForceField(
                "amber19/protein.ff19SB.xml",
                "amber19/tip3p.xml",
                *map(str, folder.glob("*.reconstruction-*/run/accepted/*.xml")),
            )
            row["particles"] = ff.createSystem(PDBFile(str(path)).topology).getNumParticles()
        except (ValueError, KeyError) as exc:
            row["system_error"] = str(exc)
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("query_python", type=Path)
    parser.add_argument(
        "--additional-sites",
        action="store_true",
        help="Separate follow-up: second and third eligible site per residue type",
    )
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(exist_ok=False)
    cases, queries = enroll(out, args.additional_sites)
    worker = ROOT / "scripts/research_dunbrack_prior.py"
    plan = out / "queries.json"
    save(
        plan,
        dict(
            cases=queries,
            inputs={c["input"]: c["source_sha"] for c in cases},
            source_hashes={str(worker): sha(worker.read_bytes())},
            init_flags=FLAGS,
            expected_revision=REVISION,
            ordinal_weights_only=True,
        ),
    )
    subprocess.run(
        [args.query_python, worker, "run", "--plan", plan, "--output", out / "private-query"],
        check=True,
    )
    answers = json.loads((out / "private-query/selection-before-native.json").read_bytes())[
        "results"
    ]
    overlay = out / "research-checkout"
    (overlay / "scripts").mkdir(parents=True)
    for sub in ("src", "tests", "docs"):
        (overlay / sub).symlink_to(ROOT / sub)
    for p in (ROOT / "scripts").glob("*.py"):
        if p.name != "reconstruct_missing_atoms.py":
            (overlay / "scripts" / p.name).symlink_to(p)
    # Import the real runner, altering only the private candidate selection callback.
    (overlay / "scripts/reconstruct_missing_atoms.py").write_text(
        f"import sys\nsys.path.insert(0,{str(ROOT)!r})\nfrom scripts.probe_public_branch_panel import research_entry\nresearch_entry()\n"
    )
    for c in cases:
        record = answers[c["label"]]
        weights = {s["well"]: s["probability"] for s in record["samples"]}
        order = sorted(record["candidates"], key=lambda a: -weights[a["well"]])
        save(
            Path(c["input"]).parent / "case.json",
            c | dict(family_order=[a["chi_degrees"] for a in order]),
        )
    arms = ("current", "prior", "legacy", "axis", "axis-prior")
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(execute, [(c, a, overlay) for c in cases for a in arms]))
    rows = [assess(c, a) for c in cases for a in arms]
    for row in rows:
        selection = out / row["case"] / row["arm"] / "selection.json"
        if selection.exists():
            row.update(json.loads(selection.read_bytes()))
    with (out / "scores.csv").open("x") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=dict.fromkeys(k for r in rows for k in r), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
