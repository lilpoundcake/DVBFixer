"""Repeat a frozen branch panel after qualifying each complete heavy-atom parent."""

import csv
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from openmm.app import ForceField, PDBFile
from scripts.chemical_reconstruction_backbone_file import insert_atoms
from scripts.chemical_reconstruction_file_controls import inventory
from scripts.probe_public_branch_panel import assess, execute, key, records, sha, xyz
from scripts.probe_ref2015_public_grid import save
from scripts.summarize_public_grid_ref2015 import summarize

from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
from dvbfixer.pdb_component_reconstruction import _component_ref, update_master_counts


def remove_records(raw, serials):
    lines = []
    for line in raw.splitlines(True):
        if line.startswith((b"ATOM  ", b"HETATM", b"ANISOU")) and int(line[6:11]) in serials:
            continue
        if line.startswith(b"CONECT") and any(
            int(line[i : i + 5]) in serials for i in range(6, len(line.rstrip()), 5)
        ):
            raise ValueError("removal would affect an explicit bond")
        lines.append(line.decode("ascii"))
    return "".join(
        update_master_counts(
            lines,
            sum(l.startswith(("ATOM  ", "HETATM")) for l in lines),
            sum(l.startswith("CONECT") for l in lines),
        )
    ).encode()


def baseline(spec, directory):
    directory.mkdir()
    raw = Path(spec["original"]).read_bytes()
    if sha(raw) != spec["original_sha"]:
        raise ValueError("deposited source changed")
    hydrogens = {int(l[6:11]) for l in records(raw) if l[76:78].strip() in (b"H", b"D")}
    source = remove_records(raw, hydrogens)
    # This is an observed-residue benchmark. SEQRES would request additional
    # *residues* from legacy. Retain the original deposit separately.
    source = b"".join(
        l for l in source.splitlines(True) if not l.startswith((b"SEQRES", b"MASTER"))
    )
    observed = records(source)
    seed = directory / "seed"
    seed.mkdir()
    path = seed / "heavy.pdb"
    path.write_bytes(source)
    execute((dict(label="parent", input=str(path)), "current", None))
    template = {key(l): xyz(l) for l in records((seed / "current/prepared.pdb").read_bytes())}
    additions = {}
    for (identity, _), mask in inventory(source).items():
        site = identity.chain_id, identity.sequence_number, identity.insertion_code
        lines, atoms = _parse_source(source)
        group = [a for a in atoms if _component_ref(a) == identity]
        points = {n: template[(*site, n)] for n in mask}
        source = insert_atoms(lines, atoms, group, points)
        additions[str(site)] = mask
    present = {key(l) for l in records(source)}
    for k in template.keys() - present:
        if k[3] == "OXT":
            lines, atoms = _parse_source(source)
            group = [a for a in atoms if (a.chain_id, a.sequence_number, a.insertion_code) == k[:3]]
            source = insert_atoms(lines, atoms, group, {"OXT": template[k]})
            additions.setdefault(str(k[:3]), []).append("OXT")
    if inventory(source) or not set(observed) <= set(records(source)):
        raise ValueError("incomplete parent or altered observation")
    path = directory / "parent.pdb"
    path.write_bytes(source)
    particles = {}
    for arm in ("legacy", "current"):
        execute((dict(label="parent", input=str(path)), arm, None))
        result = directory / arm / "prepared.pdb"
        before = {key(l) for l in records(source)}
        after = {
            key(l) for l in records(result.read_bytes()) if l[76:78].strip() not in (b"H", b"D")
        }
        if before != after:
            raise ValueError(
                f"{directory.name} {arm}: parent heavy inventory changed: {before ^ after}"
            )
        pdb = PDBFile(str(result))
        particles[arm] = (
            ForceField("amber19/protein.ff19SB.xml", "amber19/tip3p.xml")
            .createSystem(pdb.topology)
            .getNumParticles()
        )
    save(
        directory / "preflight.json",
        dict(
            deposited_sha=sha(raw),
            parent_sha=sha(source),
            removed_h=len(hydrogens),
            completed_background=additions,
            particles=particles,
        ),
    )
    return path


def main(previous, out):
    out.mkdir()
    (out / "parents").mkdir()
    old = json.loads((previous / "plan.json").read_bytes())
    parents = {}
    cases = []
    for spec in old:
        pdb_id = spec["label"].split("-")[0]
        if pdb_id not in parents:
            parents[pdb_id] = baseline(spec, out / "parents" / pdb_id)
        source = parents[pdb_id].read_bytes()
        site = tuple(spec["site"])
        tips = {spec["tip"], "CG2"}

        def targets(data, site=site, tips=tips):
            return [l for l in records(data) if key(l)[:3] == site and key(l)[3] in tips]

        chosen = targets(source)
        if len(chosen) != 2 or chosen != targets(Path(spec["original"]).read_bytes()):
            raise ValueError("target must be deposited, never a prepared reference pose")
        masked = remove_records(source, {int(l[6:11]) for l in chosen})
        if list(inventory(masked).values()) != [sorted(tips)] or set(records(source)) - set(
            records(masked)
        ) != set(chosen):
            raise ValueError("unexpected masked inventory")
        folder = out / spec["label"]
        folder.mkdir()
        inp = folder / "input.pdb"
        inp.write_bytes(masked)
        c = spec | dict(input=str(inp), source_sha=sha(masked), parent_sha=sha(source))
        cases.append(c)
        save(folder / "case.json", c)
    save(out / "plan.json", cases)
    arms = ("axis", "axis-prior", "legacy", "current")
    with ThreadPoolExecutor(5) as pool:
        list(pool.map(execute, [(c, a, previous / "overlay") for c in cases for a in arms]))
    rows = [assess(c, a) for c in cases for a in arms]
    with (out / "scores.csv").open("x") as f:
        w = csv.DictWriter(f, fieldnames=dict.fromkeys(k for r in rows for k in r))
        w.writeheader()
        w.writerows(rows)
    report(out, out / "paired.csv")


def report(out, destination):
    summarize(out, out / "pose-readback.csv")
    with (out / "pose-readback.csv").open() as f:
        rows = list(csv.DictReader(f))
    cases = {c["label"]: c for c in json.loads((out / "plan.json").read_bytes())}

    def heavy_coordinates(path):
        return {
            key(l): xyz(l)
            for l in records(path.read_bytes())
            if l[76:78].strip() not in (b"H", b"D")
        }

    for row in rows:
        case = cases[row["site"]]
        inp = Path(case["input"])
        before = heavy_coordinates(inp)
        target = {(*case["site"], n) for n in (case["tip"], "CG2")}
        for arm, name in (
            ("current", "current"),
            ("axis", "axis"),
            ("axis-prior", "ref"),
            ("legacy", "legacy"),
        ):
            if row[name + "_published"] == "True":
                after = heavy_coordinates(inp.parent / arm / "prepared.pdb")
                row[name + "_exact_heavy_inventory"] = after.keys() == before.keys() | target
                row[name + "_observed_heavy_moved_or_lost"] = sum(
                    after.get(k) != p for k, p in before.items()
                )
    with destination.open("x") as f:
        writer = csv.DictWriter(
            f, fieldnames=dict.fromkeys(k for r in rows for k in r), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main(*(Path(p).resolve() for p in sys.argv[1:]))
