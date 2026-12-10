"""Freeze masked VAL/THR cases, audit three selectors, then score saved rounded coordinates."""
import argparse
import json
from dataclasses import asdict
from pathlib import Path

from scripts.compare_branched_completion import measure, sha
from scripts.probe_paired_branch_consensus import donor_proposal

from dvbfixer.domain.structure_identity import ComponentInstanceRef
from dvbfixer.pdb_component_reconstruction import _component_ref, _parse_atom_lines
from dvbfixer.protein_completion.branched_source import plan_branched_source
from dvbfixer.protein_completion.service import complete_sidechain

ROOT = Path(__file__).resolve().parents[1]
SOURCES = ("1CTF", "1R69", "2CI2", "1BPI", "1CSP", "1PGB", "1AKI", "1BTA", "1CRN")


def save(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def enroll(out, paths=None, *, site_range=slice(0, 2), distal_only=False):
    cases = []
    if paths is None:
        paths = []
        for pdb_id in SOURCES:
            path, = (ROOT / "tests/fixtures/protein_context").glob(f"*followup/{pdb_id}.pdb")
            paths.append(path)
    for path in paths:
        pdb_id = path.stem
        original = path.read_bytes()
        atoms = [line for line in original.splitlines(True) if line.startswith(b"ATOM  ")]
        chain = atoms[0][21:22]
        lines = [line for line in atoms if line[21:22] == chain]
        for residue, branches in (("VAL", ("CG1", "CG2")), ("THR", ("OG1", "CG2"))):
            sites = dict.fromkeys(line[21:27] for line in lines if line[17:20].decode() == residue)
            for site in list(sites)[site_range]:
                for names in ((branches,) if distal_only else (branches, ("CB", *branches))):
                    label = f"{pdb_id}-{site.decode().strip().replace(' ', '')}-{residue}-{'-'.join(names)}"
                    folder = out / label
                    folder.mkdir()
                    source = b"".join(line for line in lines if not (
                        line[21:27] == site and line[12:16].decode().strip() in names)) + b"TER\nEND\n"
                    (folder / "input.pdb").write_bytes(source)
                    ref = ComponentInstanceRef(1, chain.decode(), site[1:5].decode().strip(),
                                               site[5:].decode().strip(), "", 1)
                    cases.append(dict(label=label, target=asdict(ref), names=names, source=sha(source),
                                      original=str(path.relative_to(ROOT)), original_sha=sha(original)))
    save(out / "plan.json", cases)
    return cases


def run(folder, case):
    source = (folder / "input.pdb").read_bytes()
    assert sha(source) == case["source"]
    try:
        request = plan_branched_source(source, ComponentInstanceRef(**case["target"])).request
    except ValueError as exc:
        return dict(status="admission refused", reason=str(exc))
    result = complete_sidechain(request)
    if result.selected is None:
        return dict(status="baseline refused", reason=str(result.reason))
    baseline = result.selected.additions
    if {a.atom.name for a in baseline} != set(case["names"]):
        return dict(status="mask inventory mismatch")
    audit, pdb = measure(source, request, baseline, anchored=False)
    (folder / "baseline.pdb").write_bytes(pdb)
    if not audit.accepted:
        return dict(status="baseline audit failed", audit=asdict(audit))
    candidate, donors, spread = donor_proposal(source, request, baseline)
    audit, pdb = measure(source, request, candidate, anchored=False)
    (folder / "candidate.pdb").write_bytes(pdb)
    use = audit.accepted and donors >= 3 and spread <= 0.20
    return dict(status="scored", donors=donors, spread=spread, use=use, audit=asdict(audit))


def points(data, target, names):
    atoms = _parse_atom_lines(data.decode().splitlines(True))
    return {a.name: a.position for a in atoms if _component_ref(a) == target and a.name in names}


def main():
    import math

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    out = parser.parse_args().out
    out.mkdir(exist_ok=False)
    cases = enroll(out)
    rows = {}
    for case in cases:
        folder = out / case["label"]
        row = run(folder, case)
        save(folder / "decision.json", row)
        rows[case["label"]] = row
    # All choices are frozen before consulting any deleted coordinates.
    for case in cases:
        folder = out / case["label"]
        row = rows[case["label"]]
        if row["status"] != "scored":
            continue
        ref = ComponentInstanceRef(**case["target"])
        original = (ROOT / case["original"]).read_bytes()
        assert sha(original) == case["original_sha"]
        truth = points(original, ref, case["names"])
        for arm in ("baseline", "candidate"):
            coords = points((folder / f"{arm}.pdb").read_bytes(), ref, case["names"])
            assert coords.keys() == truth.keys() == set(case["names"])
            row[arm] = math.sqrt(sum(math.dist(coords[n], truth[n])**2 for n in truth) / len(truth))
        row["selected"] = row["candidate"] if row["use"] else row["baseline"]
    save(out / "scores.json", rows)


if __name__ == "__main__":
    main()
