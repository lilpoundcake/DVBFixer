"""Site-disjoint packing replay and virtual-H directional control for THR."""
import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np
from scripts.probe_branch_contact_selection import ARCHIVE, TRANSFER, contact_scores
from scripts.probe_branch_donor_agreement import ROOT, SOURCES, enroll, points, run, save
from scripts.probe_paired_branch_consensus import sha

from dvbfixer.domain.structure_identity import ComponentInstanceRef
from dvbfixer.pdb_component_reconstruction import _component_ref, _parse_atom_lines


def unit(v):
    return v / np.linalg.norm(v)


def alignment(donor, hydrogen, acceptor):
    # 1 for a linear D-H...A; zero for a D-H-A angle <= 90 degrees.
    return max(0., np.dot(unit(hydrogen - donor), unit(acceptor - hydrogen)))**2


def polar_scores(pose, target):
    groups = {}
    for atom in _parse_atom_lines(pose.decode().splitlines(True)):
        group = groups.setdefault(_component_ref(atom), (atom.residue_name, {}))
        group[1][atom.name] = np.array(atom.position)
    thr = groups[target][1]
    oxygen = thr["OG1"]
    axis = unit(thr["CB"] - oxygen)
    distance_only = directional = 0.
    previous = {}
    for site, (residue, atoms) in groups.items():
        if site != target:
            acceptors = [("O", "C")]
            if residue in {"ASN", "ASP"}:
                acceptors.append(("OD1", "CG"))
            if residue in {"GLN", "GLU"}:
                acceptors.append(("OE1", "CD"))
            if residue == "ASP":
                acceptors.append(("OD2", "CG"))
            if residue == "GLU":
                acceptors.append(("OE2", "CD"))
            for name, base in acceptors:
                if name not in atoms or base not in atoms:
                    continue
                v = atoms[name] - oxygen
                d = np.linalg.norm(v)
                if not 2.4 <= d <= 3.5:
                    continue
                weight = math.exp(-0.5*((d-2.85)/0.35)**2)
                distance_only = max(distance_only, weight)
                # Best possible hydroxyl H on a tetrahedral cone; no observed H moved.
                perpendicular = v - np.dot(v, axis)*axis
                if np.linalg.norm(perpendicular) < 1e-10:
                    continue
                h = oxygen + 0.96*(-axis/3 + math.sqrt(8/9)*unit(perpendicular))
                if np.dot(h - atoms[name], atoms[base] - atoms[name]) <= 0:
                    directional = max(directional, weight*alignment(oxygen, h, atoms[name]))
            if (residue != "PRO" and "N" in atoms and {"C", "O"} <= previous.keys()
                    and np.linalg.norm(previous["C"] - atoms["N"]) < 1.7):
                n = atoms["N"]
                d = np.linalg.norm(n - oxygen)
                if 2.4 <= d <= 3.5:
                    weight = math.exp(-0.5*((d-2.85)/0.35)**2)
                    distance_only = max(distance_only, weight)
                    h = n + unit(previous["C"] - previous["O"])
                    if np.dot(h - oxygen, axis) <= 0:
                        directional = max(directional, weight*alignment(n, h, oxygen))
        previous = atoms
    return distance_only, directional


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=False)
    fresh = args.out / "new-sites"
    fresh.mkdir()
    paths = [next((ROOT / "tests/fixtures/protein_context").glob(f"*followup/{n}.pdb")) for n in SOURCES]
    paths.extend(ARCHIVE / sub / (n+".pdb") for sub, names in TRANSFER.items() for n in names)
    new = enroll(fresh, paths, site_range=slice(2, 6), distal_only=True)
    entries = [("new", case, fresh/case["label"]) for case in new]
    for panel in ("previous", "transfer"):
        root = args.archive / panel
        entries.extend(("old", case, root/case["label"]) for case in json.loads((root/"plan.json").read_bytes())
                       if "-THR-" in case["label"])
    rows = []
    for panel, case, folder in entries:
        result = run(folder, case) if panel == "new" else json.loads((folder/"decision.json").read_bytes())
        row = dict(panel=panel, case=case["label"], source=case["source"], status=result["status"],
                   reason=result.get("reason", ""))
        rows.append(row)
        if row["status"] != "scored":
            continue
        ok = result["audit"]["accepted"] if panel == "new" else result["geometry_ok"]
        row["geometry_ok"] = ok
        source = (folder/"input.pdb").read_bytes()
        assert sha(source) == row["source"]
        target = ComponentInstanceRef(**case["target"])
        poses = [(folder/f"{arm}.pdb").read_bytes() for arm in ("baseline", "candidate")]
        wells = [contact_scores(source, pose, target, set(case["names"])-{"CB"})["well"] for pose in poses]
        row["packing"] = bool(ok and wells[1] < wells[0]-1e-10)
        if "-THR-" in row["case"]:
            polar = [polar_scores(pose, target) for pose in poses]
            for i, method in enumerate(("distance", "direction")):
                delta = polar[1][i] - polar[0][i]
                row[method+"_delta"] = float(delta)
                row[method] = bool(ok and (delta > 1e-10 or abs(delta) <= 1e-10 and row["packing"]))
    save(args.out/"decisions.json", rows)
    for (_, case, folder), row in zip(entries, rows, strict=True):
        if row["status"] != "scored":
            continue
        original = (ROOT/case["original"]).read_bytes()
        assert sha(original) == case["original_sha"]
        target = ComponentInstanceRef(**case["target"])
        truth = points(original, target, case["names"])
        for arm in ("baseline", "candidate"):
            coords = points((folder/f"{arm}.pdb").read_bytes(), target, case["names"])
            assert coords.keys() == truth.keys() == set(case["names"])
            row[arm] = math.sqrt(sum(math.dist(truth[n], coords[n])**2 for n in truth)/len(truth))
    with (args.out/"results.csv").open("x") as stream:
        writer = csv.DictWriter(stream, fieldnames=dict.fromkeys(k for row in rows for k in row), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
