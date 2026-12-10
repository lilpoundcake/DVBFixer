"""Replay the 13 retained distal branch outliers; compare selection and attainable poses."""
import argparse
import csv
import json
import math
from dataclasses import asdict, replace
from pathlib import Path

from scripts.branched_template_baseline import preflight, template_proposal
from scripts.compare_branched_completion import measure
from scripts.probe_branch_donor_agreement import ROOT, points, save, sha

from dvbfixer.chemical_reconstruction.measurement import angle_degrees
from dvbfixer.diagnose.geometry import signed_dihedral_degrees
from dvbfixer.domain.structure_identity import ComponentInstanceRef
from dvbfixer.protein_completion.branched import BRANCHES, TETRAHEDRAL_ANGLE
from dvbfixer.protein_completion.branched_source import plan_branched_source
from dvbfixer.protein_completion.geometry import extend
from dvbfixer.protein_completion.service import complete_sidechain


def metrics(x, truth, branch, val):
    a, b = branch.first, branch.second
    errors = {n: math.dist(x[n], truth[n]) for n in (a, b)}
    rmsd = math.hypot(*errors.values()) / math.sqrt(2)
    swapped = math.hypot(math.dist(x[a], truth[b]), math.dist(x[b], truth[a])) / math.sqrt(2)

    def chi(p):
        return signed_dihedral_degrees(*(p[n] for n in ("N", "CA", "CB", a)))

    angles = {}
    for triple in (("CA", "CB", a), ("CA", "CB", b), (a, "CB", b)):
        angles["-".join(triple)] = abs(angle_degrees(*(x[n] for n in triple))
                                        - angle_degrees(*(truth[n] for n in triple)))
    return dict(rmsd=rmsd, atom_errors=errors, chi=chi(x), chi_error=abs((chi(x)-chi(truth)+180)%360-180),
                bond_errors={n: abs(math.dist(x[n], x["CB"])-math.dist(truth[n], truth["CB"])) for n in (a,b)},
                angle_errors=angles, symmetry_rmsd=min(rmsd, swapped) if val else None)


def checked_pose(source, request, additions, path):
    audit, pdb = measure(source, request, additions, anchored=False)
    path.write_bytes(pdb)
    return dict(passed=audit.accepted, audit=asdict(audit))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=False)
    plan = {c["label"]: c for c in json.loads((args.archive/"new-sites/plan.json").read_bytes())}
    with (args.archive/"results.csv").open() as stream:
        cases = [plan[r["case"]] for r in csv.DictReader(stream) if r["panel"] == "new" and r["status"] == "scored"
                 and float(r["baseline"]) > .5 and (r["geometry_ok"] != "True" or float(r["candidate"]) > .5)]
    if len(cases) != 13:
        raise ValueError("expected the declared 13 outliers")
    save(args.out/"plan.json", cases)
    save(args.out/"environment.json", preflight())
    report = {}
    for c in cases:
        label = c["label"]
        folder = args.out/label
        folder.mkdir()
        prior = args.archive/"new-sites"/label
        source = (prior/"input.pdb").read_bytes()
        assert sha(source) == c["source"]
        target = ComponentInstanceRef(**c["target"])
        request = plan_branched_source(source, target).request
        result = complete_sidechain(request)
        branch = BRANCHES[request.residue_name]
        obs = {o.atom.name:o.xyz for o in request.observations if o.atom.component == target}
        poses = {}

        for i, attempt in enumerate(result.attempts):
            candidate = attempt.candidate
            poses[f"own{i}"] = checked_pose(source, request, candidate.additions, folder/f"own{i}.pdb")
            poses[f"own{i}"]["generation_audit"] = asdict(attempt.audit)
            for delta in (-30, -15, 15, 30):
                additions = []
                for atom in candidate.additions:
                    first = atom.atom.name == branch.first
                    xyz = extend(obs["N"], obs["CA"], obs["CB"], branch.first_length if first else branch.second_length,
                                 TETRAHEDRAL_ANGLE, candidate.torsion_degrees+delta+(0 if first else branch.second_chi_offset))
                    additions.append(replace(atom, xyz=xyz))
                name = f"own{i}_{delta:+d}"
                poses[name] = checked_pose(source, request, tuple(additions), folder/f"{name}.pdb")
        chosen = f"own{result.selected_index}"
        assert (folder/f"{chosen}.pdb").read_bytes() == (prior/"baseline.pdb").read_bytes()
        try:
            template = template_proposal(source, request, retain_snapshot=lambda snap, dest=folder: save(
                dest/f"template-seed-{snap.seed}.json", asdict(snap)))
        except ValueError as exc:
            blocker = str(exc)
        else:
            poses["pdbfixer"] = checked_pose(source, request, template.additions, folder/"pdbfixer.pdb")
            blocker = None
        report[label] = dict(selected=chosen, poses=poses, template_blocker=blocker)
        save(folder/"audits.json", report[label])
    summary = []
    for c in cases:
        label = c["label"]
        row = report[label]
        poses = row["poses"]
        folder = args.out/label
        target = ComponentInstanceRef(**c["target"])
        residue = "VAL" if "-VAL-" in label else "THR"
        branch = BRANCHES[residue]
        names = {"N", "CA", "CB", branch.first, branch.second}
        original = (ROOT/c["original"]).read_bytes()
        assert sha(original) == c["original_sha"]
        truth = points(original, target, names)
        source = (args.archive/"new-sites"/label/"input.pdb").read_bytes()
        request = plan_branched_source(source, target).request
        native = tuple(replace(a, xyz=truth[a.atom.name]) for a in complete_sidechain(request).selected.additions)
        poses["native_control"] = checked_pose(source, request, native, folder/"native_control.pdb")
        for name, pose in poses.items():
            pose.update(metrics(points((folder/f"{name}.pdb").read_bytes(), target, names), truth, branch, residue=="VAL"))
        eligible = {n:p for n,p in poses.items() if n.startswith("own") and p["passed"]}
        standard = {n:p for n,p in eligible.items() if "_" not in n and p["generation_audit"]["accepted"]}
        best = min(standard, key=lambda n: standard[n]["rmsd"])
        fine = min(eligible, key=lambda n: eligible[n]["rmsd"])
        t = poses.get("pdbfixer", {})
        summary.append(dict(case=label, selected=row["selected"], selected_rmsd=poses[row["selected"]]["rmsd"],
                            best_standard=best, standard_rmsd=poses[best]["rmsd"], best_fine=fine,
                            fine_rmsd=poses[fine]["rmsd"], pdbfixer_rmsd=t.get("rmsd"), pdbfixer_pass=t.get("passed"),
                            native_pass=poses["native_control"]["passed"], template_blocker=row["template_blocker"]))
        save(folder/"metrics.json", row)
    with (args.out/"summary.csv").open("x") as stream:
        writer = csv.DictWriter(stream, fieldnames=summary[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(summary)


if __name__ == "__main__":
    main()
