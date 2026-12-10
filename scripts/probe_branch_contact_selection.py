"""Compare external heavy-atom packing and repulsion on two fixed branch poses."""
import argparse
import csv
import math
from pathlib import Path

import numpy as np
from scripts.chemical_reconstruction_trp_packing import contact_terms
from scripts.probe_branch_donor_agreement import ROOT, enroll, points, run, save
from scripts.probe_paired_branch_consensus import sha

from dvbfixer.diagnose.geometry import VDW_RADII_ANGSTROM
from dvbfixer.domain.structure_identity import ComponentInstanceRef
from dvbfixer.pdb_component_reconstruction import _component_ref, _parse_atom_lines

ARCHIVE = ROOT / "tmp/chemical-reconstruction-cycle-solver-v1"
TRANSFER = {
    "trp-independent-sources": ("1FNA", "1IGD", "1SHG", "1TEN", "2LZM"),
    "trp-new-sources-01": ("1LZT", "1PHT", "2CAB", "2PTN"),
    "trp-packing-sources-01": ("1AZU", "1BEB", "1OVA", "1PCY"),
}


def contact_scores(source, pose, target, distal):
    env = [a for a in _parse_atom_lines(source.decode().splitlines(True)) if _component_ref(a) != target]
    xyz = np.array([a.position for a in env])
    radii = np.array([VDW_RADII_ANGSTROM[a.element] for a in env])
    terms = []
    for atom in _parse_atom_lines(pose.decode().splitlines(True)):
        if _component_ref(atom) == target and atom.name in distal:
            distances = np.linalg.norm(xyz - atom.position, axis=1)
            terms.append((VDW_RADII_ANGSTROM[atom.element] + radii) / distances)
    if len(terms) != len(distal):
        raise ValueError("incomplete distal-atom inventory")
    return dict(zip(("well", "repulsion"), contact_terms(np.concatenate(terms)), strict=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    out = parser.parse_args().out
    out.mkdir(exist_ok=False)
    panels = {"previous": None, "transfer": [ARCHIVE / sub / (name + ".pdb")
              for sub, names in TRANSFER.items() for name in names]}
    rows = []
    for panel, paths in panels.items():
        root = out / panel
        root.mkdir()
        for case in enroll(root, paths):
            folder = root / case["label"]
            result = run(folder, case)
            row = dict(panel=panel, case=case["label"], source_sha256=case["source"],
                       status=result["status"], reason=result.get("reason", ""))
            if result["status"] == "scored":
                ref = ComponentInstanceRef(**case["target"])
                source = (folder / "input.pdb").read_bytes()
                distal = set(case["names"]) - {"CB"}
                scores = {arm: contact_scores(source, (folder / f"{arm}.pdb").read_bytes(), ref, distal)
                          for arm in ("baseline", "candidate")}
                ok = result["audit"]["accepted"]
                row.update(geometry_ok=ok, donors=result["donors"], agree=result["use"])
                for term, value in scores["candidate"].items():
                    row[term + "_delta"] = value - scores["baseline"][term]
                    row["use_" + term] = ok and row[term + "_delta"] < -1e-10
            save(folder / "decision.json", row)
            rows.append((case, row))
    for case, row in rows:
        if row["status"] != "scored":
            continue
        folder = out / row["panel"] / row["case"]
        original = (ROOT / case["original"]).read_bytes()
        if sha(original) != case["original_sha"]:
            raise ValueError("held-out source digest changed")
        ref = ComponentInstanceRef(**case["target"])
        truth = points(original, ref, case["names"])
        for arm in ("baseline", "candidate"):
            coords = points((folder / f"{arm}.pdb").read_bytes(), ref, case["names"])
            if coords.keys() != truth.keys() or truth.keys() != set(case["names"]):
                raise ValueError("scoring inventory mismatch")
            row[arm] = math.sqrt(sum(math.dist(truth[n], coords[n])**2 for n in truth) / len(truth))
    records = [row for _, row in rows]
    fields = dict.fromkeys(k for row in records for k in row)
    with (out / "results.csv").open("x") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


if __name__ == "__main__":
    main()
