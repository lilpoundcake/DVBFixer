"""Reopen the frozen TYR start control, optimize each label once, then score."""
from __future__ import annotations

import argparse
import json
import traceback
from pathlib import Path

import numpy as np
from scripts.chemical_reconstruction_aromatic_comparison import git, sha
from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import COHORT_PIN, pinned
from scripts.chemical_reconstruction_aromatic_ranking import rank_pool
from scripts.chemical_reconstruction_tyr_seed_control import source_cases

from dvbfixer.chemical_reconstruction.cycle_audit import round_cycle_additions
from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.cycle_s1_intrinsic import intrinsic_environment
from dvbfixer.chemical_reconstruction.cycle_solve_plan import record_bytes
from dvbfixer.chemical_reconstruction.cycle_source_intrinsic import read_source_intrinsic
from dvbfixer.chemical_reconstruction.cycle_source_placement import PlacementFailure, _solve_pose
from dvbfixer.chemical_reconstruction.cycle_source_placement_readback import (
    _vectors,
    _verify_members,
)
from dvbfixer.chemical_reconstruction.cycle_source_pose import SourcePose
from dvbfixer.chemical_reconstruction.cycle_source_pose_audit import audit_source_return
from dvbfixer.chemical_reconstruction.heldout_scoring import measure_heavy_holdout

SEEDS = ROOT/"aromatic-tyr-seeds-01"
SEED_PIN = "9475f8b6499198e53cb57625725b820bc357d0deac97548bb1450cf3694258cd"
PROTOCOL = Path("docs/plans/chemical-reconstruction-tyr-geometric-solve.md")


def verify_start(source, branch, index, row, saved):
    if row["start"] != saved["x"] or row["start_additions"] != saved["raw"]:
        raise ValueError("unbound TYR start")
    x = np.array(saved["x"])
    raw, rounded = observations(saved["raw"]), observations(saved["rounded"])
    reports, findings = audit_source_return(source, branch, index, x, raw, rounded)
    if record_bytes((reports, findings)) != record_bytes((saved["audits"], saved["findings"])):
        raise ValueError("TYR start independent audits")
    constants = _vectors(source, branch, index, x, raw, row, "start_")
    if not np.array_equal(constants, row["constants"]):
        raise ValueError("TYR constant rows")
    return raw, constants


def run_cell(case, source, parent, directory, seed_members, environment, *, seed_dir=SEEDS, seed_pin=SEED_PIN,
             residue="TYR"):
    branches = read_source_intrinsic(source, parent)
    run = OwnedRun(directory)
    run.write("runtime.json", dict(environment=environment, unavailable=None))
    run.write("admission.json", source.admission)
    starts, ranks, labels = {}, [], {}
    for i, record in enumerate(branches):
        branch = record.solver
        for j in range(8):
            name = f"placement-{i:02}-{j}.json"
            seed_name = f"{case}-{i}-{j}-geometric.json"
            saved = json.loads(pinned(seed_dir/seed_name, seed_members[seed_name]))
            if not (branch.success and branch.raw_audit.passed and branch.rounded_audit.passed):
                if saved["status"] != "intrinsic-not-qualified":
                    raise ValueError("ineligible intrinsic seed")
                row = dict(candidate=branch.candidate, orientation=branch.orientation, index=j,
                           calls=dict(objective=0, inequality=0), iterations=[],
                           status="intrinsic-not-qualified", reason=branch.reason)
                run.write(name, row)
                labels[name] = dict(status=row["status"], reason=row["reason"])
                continue
            starts[branch.candidate, branch.orientation, j] = saved
            pose = SourcePose(source.problem.source, source.admission, branch, j)
            parameters = np.asarray(saved["x"])
            if record_bytes(pose.additions(parameters)) != record_bytes(saved["raw"]):
                raise ValueError("seed transport changed before dispatch")
            row = dict(candidate=branch.candidate, orientation=branch.orientation, index=j,
                       calls=dict(objective=0, inequality=0), iterations=[])
            try:
                _solve_pose(source, branch, j, row, pose, parameters)
            except PlacementFailure as exc:
                row.update(status="numerical-failure", reason=str(exc))
            except (Exception, KeyboardInterrupt) as exc:
                row.update(status="aborted", reason=str(exc))
                raise
            finally:
                if "last_finite" in row:
                    kind, x, values = row["last_finite"]
                    row["last_finite"] = kind, x.tolist(), values.tolist()
                run.write(name, row)
            labels[name] = dict(start_pass=not saved["findings"], status=row["status"], success=row.get("success"),
                                final_findings=row.get("findings"), message=row.get("message",row.get("reason")))
            if row["status"] == "accepted":
                ranks.append((row["objective"], row["movement"], i, j))

    def checked(source, branch, index, row):
        return verify_start(source, branch, index, row, starts[branch.candidate, branch.orientation, index])

    manifest = dict(kind=f"private-retained-{residue.lower()}-geometric-solve-v1", seeds=seed_pin,
                    parent_sha256=sha((parent/"manifest.json").read_bytes()),
                    selected=min(ranks)[2:] if ranks else None, members=dict(run.members))
    _verify_members(source, branches, directory, manifest, checked)
    run.write("manifest.json", manifest)
    decision = rank_pool(source.problem.source, directory, manifest)
    return dict(decision, labels=labels, manifest_sha256=sha(record_bytes(manifest)))


def run(output):
    runtime, unavailable = intrinsic_environment()
    if unavailable or git("status", "--porcelain"):
        raise ValueError("TYR execution requires available frozen runtime and clean tree")
    seeds = json.loads(pinned(SEEDS/"complete.json", SEED_PIN))["members"]
    run = OwnedRun(output)
    run.write("snapshot.json", dict(commit=git("rev-parse","HEAD"), protocol_sha256=sha(PROTOCOL.read_bytes()),
                                    runtime=runtime, seeds=SEED_PIN))
    decisions, requests = {}, {}
    for case, source, directory, _ in source_cases():
        requests[case] = source.problem.source
        try:
            decisions[case] = run_cell(case, source, directory.parent/"intrinsic", output/case, seeds, runtime)
        except Exception:
            decisions[case] = dict(error=traceback.format_exc())
        print(case, decisions[case].get("ranked"), decisions[case].get("error",""), flush=True)
    run.write("decisions.json", decisions)
    cohort = ROOT/"cohort-02"
    members = json.loads(pinned(cohort/"complete.json", COHORT_PIN))["members"]
    results = {}
    for case, decision in decisions.items():
        if not decision.get("ranked"):
            continue
        name = case+"/reference.json"
        ref = observations(json.loads(pinned(cohort/name, members[name])))
        manifest = json.loads(pinned(output/case/"manifest.json", decision["manifest_sha256"]))
        def score(additions, request=requests[case], reference=ref):
            return measure_heavy_holdout(request, additions, reference)[1]
        scores = {}
        for arm in ("baseline", "ranked"):
            name = decision[arm]
            row = json.loads(pinned(output/case/name, manifest["members"][name]))
            start = observations(row["start_additions"])
            scores[arm] = dict(label=name, start_rounded=score(round_cycle_additions(start)),
                               final_raw=score(observations(row["raw"])), final_rounded=score(observations(row["rounded"])))
        name = case+"/measurements.json"
        old = json.loads(pinned(cohort/name, members[name]))
        for arm in ("original-rounded", "seeded-PDBFixer-rounded"):
            scores[arm] = dict(rmsd=old[arm]["rmsd_angstrom"], geometry=old[arm]["geometry"]["passed"])
        results[case] = scores
    run.write("results.json", results)
    run.write("complete.json", dict(members=dict(run.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    run(**vars(parser.parse_args()))
