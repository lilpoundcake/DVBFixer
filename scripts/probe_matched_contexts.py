"""Companion parent-controlled panels: ligand/metal, disulfide, and observed H."""

import json
import math
import sys
from pathlib import Path

from openmm.app import ForceField, PDBFile
from scripts.probe_matched_coverage import clean_mask, declare, execute, finish, groups
from scripts.probe_public_branch_panel import ARCHIVE, ROOT, key, records, save, sha, xyz


def parent_check(path, flags, xml, legacy_flags=()):
    results = {}
    original = {
        key(l): xyz(l) for l in records(path.read_bytes()) if l[76:78].strip() not in (b"H", b"D")
    }
    for arm in ("chemical", "legacy"):
        execute((dict(input=str(path), flags=flags, legacy_flags=legacy_flags), arm))
        p = path.parent / arm / "prepared.pdb"
        if not p.exists():
            results[arm] = dict(reason=(p.parent / "run.log").read_text().strip().splitlines()[-1])
            continue
        emitted = sorted(p.parent.glob("*.reconstruction-*/run/accepted/*.xml"))
        supplement = emitted if arm == "chemical" else xml
        try:
            pdb = PDBFile(str(p))
            ff = ForceField(
                "amber19/protein.ff19SB.xml", "amber19/tip3p.xml", *map(str, supplement)
            )
            particles = ff.createSystem(pdb.topology).getNumParticles()
        except Exception as exc:
            results[arm] = dict(reason=str(exc))
            continue
        after = {
            key(l): xyz(l) for l in records(p.read_bytes()) if l[76:78].strip() not in (b"H", b"D")
        }
        results[arm] = dict(particles=particles, heavy_fixed=after == original)
    save(path.parent / "parent-check.json", results)
    return all(r.get("heavy_fixed") for r in results.values())


def hydrogen_panel(out, parents):
    native = ARCHIVE / "trp-independent-sources/1FNA.pdb"
    base = ROOT / "tmp/prepared-grid-03/parents/1FNA/parent.pdb"
    assert (
        sha(native.read_bytes())
        == json.loads(base.with_name("preflight.json").read_bytes())["deposited_sha"]
    )
    hs = {key(l): l for l in records(native.read_bytes()) if l[76:78].strip() == b"H"}
    gr = groups(base.read_bytes())
    eligible = [
        k
        for k, g in gr.items()
        if g["CA"][17:20] == b"THR" and all((*k, n) in hs for n in ("H", "HG1"))
    ]
    cases = []
    for site in eligible[:2]:
        outside = next(k for k in hs if k[:3] != site and k[3] == "H" and k[:3] in gr)
        for mode, retain in (
            ("no-H", []),
            ("outside", [outside]),
            ("target-NH", [outside, (*site, "H")]),
            ("orphan-OH", [outside, (*site, "H"), (*site, "HG1")]),
        ):
            dest = parents / ("1FNA-" + site[1] + "-" + mode)
            dest.mkdir()
            p = dest / "parent.pdb"
            lines = []
            for l in base.read_bytes().splitlines(True):
                lines.append(l)
                if l.startswith(b"ATOM") and key(l)[3] == "CA":
                    for i, k in enumerate(retain):
                        if k[:3] == key(l)[:3]:
                            lines.append(hs[k][:6] + f"{9000 + i:5}".encode() + hs[k][11:])
            p.write_bytes(b"".join(lines))
            if parent_check(p, [], []):
                for rep in range(1, 4):
                    cases.append(
                        declare(out, p, "hydrogen", mode, {site: ["OG1", "CG2"]}, suffix=f"-r{rep}")
                    )
    return cases


def complexes(out, parents, heavy_ligand_replay=None):
    sources = ARCHIVE / "real-complex-prepare-01"
    entries = json.loads(next(ARCHIVE.glob("public-states-panel-*/results.json")).read_bytes())
    cases = []
    for pdb_id, path, components in [
        ("1CTF", ROOT / "tests/fixtures/protein_context/independent_followup/1CTF.pdb", ("SO4",)),
        ("1STP", ARCHIVE / "mixed-file-driver-01/1STP.pdb", ("BTN",)),
        ("2GBP", sources / "sources/2GBP.pdb", ("BGC", "CA")),
        ("1CA2", sources / "sources/1CA2.pdb", ("ZN",)),
    ]:
        if heavy_ligand_replay and pdb_id not in ("1STP", "2GBP"):
            continue
        dest = parents / pdb_id
        dest.mkdir()
        if pdb_id == "1CA2":
            cif = sources / "ccd/ZN.cif"
            flags = ["--ccd", "ZN", str(cif), sha(cif.read_bytes())]
        else:
            entry = next(x for x in entries if x["case"].startswith(pdb_id))
            flags = [
                x
                for x in entry["command"][entry["command"].index("--clean-conect") + 1 :]
                if x != "--observed-fragments"
            ]
        seed = dest / "seed"
        if heavy_ligand_replay:
            seed = heavy_ligand_replay / "parents" / pdb_id / "seed"
        else:
            seed.mkdir()
            initial = seed / "input.pdb"
            initial.write_bytes(
                b"".join(
                    l
                    for l in path.read_bytes().splitlines(True)
                    if not l.startswith((b"SEQRES", b"MASTER"))
                )
            )
            execute((dict(input=str(initial), flags=flags), "chemical"))
        seedp = seed / "chemical/prepared.pdb"
        if not seedp.exists():
            save(
                dest / "parent-check.json",
                dict(seed=(seed / "chemical/run.log").read_text().strip().splitlines()[-1]),
            )
            continue
        prepared = seedp.read_bytes()
        # Keep the qualified ligand microspecies. Remove only protein and water H.
        omit = {
            key(l)
            for l in records(prepared)
            if l[76:78].strip() in (b"H", b"D")
            and (heavy_ligand_replay or l.startswith(b"ATOM") or l[17:20] == b"HOH")
        }
        p = dest / "parent.pdb"
        p.write_bytes(clean_mask(prepared, omit))
        xml = list(
            map(str, sorted((seed / "chemical").glob("*.reconstruction-*/run/accepted/*.xml")))
        )
        legacy_flags = []
        if heavy_ligand_replay:
            smiles = {
                "1STP": "BTN=OC(=O)CCCC[C@@H]1SC[C@@H]2NC(=O)N[C@H]12",
                "2GBP": "BGC=OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
            }
            legacy_flags = ["--smiles", smiles[pdb_id]]
        if not parent_check(p, flags, xml, legacy_flags):
            continue
        source = p.read_bytes()
        deposited = {key(l): xyz(l) for l in records(path.read_bytes())}
        rows = records(source)
        for comp in components:
            metals = comp in ("CA", "ZN")
            lig = [
                l
                for l in rows
                if l.startswith(b"HETATM")
                and l[17:20].decode().strip() == comp
                and l[76:78].strip() != b"H"
            ]
            options = []
            for l in rows:
                n = key(l)[3]
                if (
                    not l.startswith(b"ATOM")
                    or n in ("N", "CA", "C", "O", "OXT", "CB")
                    or n[0] not in "ONCS"
                ):
                    continue
                if deposited.get(key(l)) != xyz(l):
                    continue
                near = min(lig, key=lambda x: math.dist(xyz(l), xyz(x)))
                d = math.dist(xyz(l), xyz(near))
                if d <= (2.8 if metals else 4.0):
                    options.append((d, key(l), key(near), l[17:20].decode()))
            done = set()
            for _, k, target, res in sorted(options):
                if k[:3] in done:
                    continue
                cases.append(
                    declare(
                        out,
                        p,
                        "context",
                        "metal" if metals else "ligand",
                        {k[:3]: [k[3]]},
                        suffix="-" + comp,
                        flags=flags + (["--damaged-his-hip"] if res == "HIS" else []),
                        xml=xml,
                        contact=(k, target),
                    )
                )
                cases[-1]["legacy_flags"] = legacy_flags
                done.add(k[:3])
                if len(done) == 2:
                    break
    return cases


def main(out):
    out.mkdir()
    parents = out / "parents"
    parents.mkdir()
    cases = hydrogen_panel(out, parents) + complexes(out, parents)
    p = ROOT / "tmp/branch-anchor-vote-01/parents/1CRN/parent.pdb"
    for i, j in (("3", "40"), ("4", "32"), ("16", "26")):
        cases.append(
            declare(
                out,
                p,
                "context",
                "disulfide",
                {("A", i, ""): ["SG"]},
                edge=(("A", i, "", "SG"), ("A", j, "", "SG")),
            )
        )
    finish(out, cases)


if __name__ == "__main__":
    dest = Path(sys.argv[1]).resolve()
    if len(sys.argv) > 2:
        dest.mkdir()
        (dest / "parents").mkdir()
        finish(dest, complexes(dest, dest / "parents", Path(sys.argv[2]).resolve()))
    else:
        main(dest)
