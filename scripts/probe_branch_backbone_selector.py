"""Private fixed-pool VAL/THR family ranking and within-family mean control."""
import argparse
import csv
import json
import subprocess
from dataclasses import replace
from pathlib import Path

from scripts.branched_template_baseline import template_proposal
from scripts.probe_branch_contact_selection import ARCHIVE
from scripts.probe_branch_donor_agreement import ROOT, enroll, points, save, sha
from scripts.probe_branch_tail import checked_pose, metrics
from scripts.research_dunbrack_prior import FLAGS, REVISION

from dvbfixer.domain.structure_identity import ComponentInstanceRef
from dvbfixer.ffutils.geometry import ChiralityError
from dvbfixer.protein_completion.backbone import backbone_angles
from dvbfixer.protein_completion.branched import BRANCHES, TETRAHEDRAL_ANGLE
from dvbfixer.protein_completion.branched_source import plan_branched_source
from dvbfixer.protein_completion.geometry import extend
from dvbfixer.protein_completion.service import complete_sidechain


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("query_python", type=Path)
    args = parser.parse_args()
    out = args.out
    out.mkdir(exist_ok=False)
    paths = [ARCHIVE/"trp-packing-sources-01"/(n+".pdb") for n in
             ("1GCS", "1PFL", "1REI", "1TTA", "2CPL")]
    paths.extend([ARCHIVE/"trp-new-sources-01/1MBN.pdb",
                  ROOT/"tmp/pdbfixer-research/prospective-chi-guard-inputs-01/1ENH.pdb",
                  ROOT/"tmp/pdbfixer-research/prospective-chi-guard-inputs-01/1QYS.pdb"])
    fresh = enroll(out, paths, site_range=slice(0, 4), distal_only=True)
    tail = json.loads((ROOT/"tmp/branch-tail-02/plan.json").read_bytes())
    for c in tail:
        folder = out/c["label"]
        folder.mkdir()
        src = ROOT/"tmp/branch-polar-selection-01/new-sites"/c["label"]/"input.pdb"
        (folder/"input.pdb").write_bytes(src.read_bytes())
    cases = fresh + tail
    save(out/"enrollment.json", cases)
    queries, inputs, rows, ready = [], {}, {}, {}
    for c in cases:
        name = c["label"]
        folder = out/name
        path = folder/"input.pdb"
        source = path.read_bytes()
        assert sha(source) == c["source"]
        inputs[str(path)] = c["source"]
        target = ComponentInstanceRef(**c["target"])
        row = rows[name] = dict(case=name, panel="held" if c in fresh else "tail", source=c["source"])
        try:
            request = plan_branched_source(source, target).request
        except ValueError as exc:
            row.update(status="admission refused", reason=str(exc))
            continue
        result = complete_sidechain(request)
        if result.selected is None:
            row.update(status="baseline refused", reason=result.reason)
            continue
        try:
            phi, psi = backbone_angles(request)
        except ValueError as exc:
            row.update(status="backbone unavailable", reason=str(exc))
            continue
        obs = {o.atom.name:o.xyz for o in request.observations if o.atom.component == target}
        candidates = []
        for i, attempt in enumerate(result.attempts):
            check = checked_pose(source, request, attempt.candidate.additions, folder/f"family{i}.pdb")
            save(folder/f"family{i}.json", check)
            candidates.append(dict(index=i, chi_degrees=attempt.candidate.torsion_degrees,
                                   common_accepted=check["passed"] and attempt.audit.accepted))
        if not candidates[result.selected_index]["common_accepted"]:
            row.update(status="baseline audit failed")
            continue
        ready[name] = request, result, obs
        row.update(status="evaluated", baseline_index=result.selected_index)
        queries.append(dict(id=name, group=row["panel"], status="query_ready", residue_name=request.residue_name,
                            candidates=candidates, phi_degrees=phi, psi_degrees=psi))
    plan = out/"query.json"
    worker = Path("scripts/research_dunbrack_prior.py")
    save(plan, dict(cases=queries, inputs=inputs, source_hashes={str(worker):sha(worker.read_bytes())},
                    expected_revision=REVISION, init_flags=FLAGS, ordinal_weights_only=True))
    subprocess.run([args.query_python, worker, "run", "--plan", plan, "--output", out/"private-query"], check=True)
    rankings = json.loads((out/"private-query/selection-before-native.json").read_bytes())["results"]
    for name, (request, result, obs) in ready.items():
        row = rows[name]
        folder = out/name
        source = (folder/"input.pdb").read_bytes()
        record = rankings[name]
        i = record["selected_index"]
        well = record["candidates"][i]["well"]
        sample, = [s for s in record["samples"] if s["well"] == well]
        branch = BRANCHES[request.residue_name]
        additions = []
        for a in result.attempts[i].candidate.additions:
            first = a.atom.name == branch.first
            xyz = extend(obs["N"], obs["CA"], obs["CB"], branch.first_length if first else branch.second_length,
                         TETRAHEDRAL_ANGLE, sample["mean_degrees"]+(0 if first else branch.second_chi_offset))
            additions.append(replace(a, xyz=xyz))
        audit = checked_pose(source, request, tuple(additions), folder/"mean.pdb")
        save(folder/"mean.json", audit)
        row.update(prior_index=i, mean_pass=audit["passed"])
        try:
            template = template_proposal(source, request)
        except (ValueError, ChiralityError) as exc:
            row.update(template_status=str(exc))
        else:
            audit = checked_pose(source, request, template.additions, folder/"template.pdb")
            save(folder/"template.json", audit)
            row.update(template_status="passed" if audit["passed"] else "audit failed")
    save(out/"decisions.json", rows)
    for c in cases:
        name = c["label"]
        if name not in ready:
            continue
        request, _, _ = ready[name]
        row = rows[name]
        branch = BRANCHES[request.residue_name]
        names = {"N", "CA", "CB", branch.first, branch.second}
        raw = (ROOT/c["original"]).read_bytes()
        assert sha(raw) == c["original_sha"]
        truth = points(raw, request.residue, names)
        prior = f"family{row['prior_index']}"
        files = dict(baseline=f"family{row['baseline_index']}", prior=prior, refined="mean" if row["mean_pass"] else prior)
        if (out/name/"template.pdb").is_file():
            files["template"] = "template"
        for arm, file in files.items():
            xyz = points((out/name/(file+".pdb")).read_bytes(), request.residue, names)
            m = metrics(xyz, truth, branch, request.residue_name == "VAL")
            row[arm] = m["rmsd"]
            row[arm+"_chi_error"] = m["chi_error"]
    with (out/"scores.csv").open("x") as stream:
        writer = csv.DictWriter(stream, fieldnames=dict.fromkeys(k for r in rows.values() for k in r), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows.values())


if __name__ == "__main__":
    main()
