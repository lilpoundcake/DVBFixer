"""Sealed eight-cell source placement; score only after every cell has closed."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
import traceback
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree

from scripts.chemical_reconstruction_all20_controls import HEAVY_POLICY
from scripts.chemical_reconstruction_aromatic_inputs import COHORT_PIN, MASKS, S0_PIN, pinned

from dvbfixer.chemical_reconstruction.comparison_metrics import measure_common_heavy
from dvbfixer.chemical_reconstruction.contracts import Observation
from dvbfixer.chemical_reconstruction.cycle_contract import (
    CycleConstructionProblem,
    constraint_request,
)
from dvbfixer.chemical_reconstruction.cycle_ft1_audit import audit_ft1_plan
from dvbfixer.chemical_reconstruction.cycle_ft1_contract import FT1FamilyPlan
from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.cycle_s1_contract import S1Admission
from dvbfixer.chemical_reconstruction.cycle_s1_intrinsic import intrinsic_environment
from dvbfixer.chemical_reconstruction.cycle_solve_plan import record_bytes
from dvbfixer.chemical_reconstruction.cycle_source import CycleSourceMetadata
from dvbfixer.chemical_reconstruction.cycle_source_intrinsic import (
    PlacementSource,
    run_source_intrinsic,
)
from dvbfixer.chemical_reconstruction.cycle_source_placement import (
    replay_source_seeds,
    run_source_placement,
)
from dvbfixer.chemical_reconstruction.cycle_topology_plan import CycleTopologyPlan
from dvbfixer.chemical_reconstruction.research_decode import decode_research_record

REVIEW_PIN = "a9edfb209574ddcaf943bebf2047f6400fd545499940f24cf988509845094ce1"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def git(*args):
    return subprocess.check_output(["git", *args], text=True).strip()


def run(root, output, junit, fast_log):
    cohort, s0, review = root/"cohort-02", root/"topology-s0/controls-01", root/"aromatic-placement-inputs-01"
    members = json.loads(pinned(cohort/"complete.json", COHORT_PIN))["members"]
    reviewed = json.loads(pinned(review/"manifest.json", REVIEW_PIN))["members"]
    plans = {r["id"]: r.get("plan_digest") for r in json.loads(pinned(s0/"summary.json", S0_PIN))["controls"]}
    cases = [r["id"] for r in json.loads(pinned(review/"summary.json", reviewed["summary.json"]))["rows"]]
    expected = [f"{pdb}-{res}-{mask}" for pdb in ("1TIM", "1CRN", "2CI2") for res, mask in MASKS.items()
                if (pdb, res) != ("1CRN", "TRP")]
    suite = ElementTree.fromstring(junit.read_bytes()).find("testsuite")
    fast = fast_log.read_bytes()
    runtime, unavailable = intrinsic_environment()
    if (git("status", "--porcelain") or cases != expected or unavailable or suite is None
            or [int(suite.get(k)) for k in ("tests", "errors", "failures", "skipped")] != [488, 0, 0, 0]
            or b"4519 passed, 3 skipped, 33 deselected" not in fast):
        raise ValueError("aromatic-comparison-preflight")

    def load(case):
        def member(name):
            return pinned(cohort/case/name, members[f"{case}/{name}"])

        problem = decode_research_record(member("r1/problem.json"), CycleConstructionProblem)
        metadata = decode_research_record(member("r1/metadata.json"), CycleSourceMetadata)
        topology = decode_research_record((s0/(case+".json")).read_bytes(), CycleTopologyPlan)
        if topology.digest != plans[case]:
            raise ValueError("aromatic-comparison-topology")
        name = case+".admission.json"
        admission = decode_research_record(pinned(review/name, reviewed[name]), S1Admission)
        source = PlacementSource(problem, member("prepared.pdb"), metadata, topology, admission)
        name = case+".ft1.json"
        audit_ft1_plan(source.authenticated_scalars(), decode_research_record(pinned(review/name, reviewed[name]), FT1FamilyPlan))
        return source

    commit = git("rev-parse", "HEAD")
    run = OwnedRun(output)
    run.write("snapshot.json", dict(commit=commit, runtime=runtime, interpreter=sys.executable,
              thread_environment={k: os.environ.get(k) for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS",
                                                                  "VECLIB_MAXIMUM_THREADS")},
              junit_sha256=sha(junit.read_bytes()), fast_log_sha256=sha(fast), cases=cases,
              review_pin=REVIEW_PIN, s0_pin=S0_PIN, cohort_pin=COHORT_PIN,
              comparator="retained original and seeded-PDBFixer; no resampling",
              selection="frozen source placement; no retries, all masks, exact-name fixed-frame raw and rounded"))
    outcomes = {}
    for case in cases:
        cell = output/case
        cell.mkdir()
        try:
            source = load(case)
            branches = run_source_intrinsic(source, cell/"intrinsic")
            selected = run_source_placement(source, cell/"intrinsic", cell/"placement")
            replayed = replay_source_seeds(source, cell/"intrinsic", cell/"placement")
            rows = [json.loads(p.read_bytes()) for p in sorted((cell/"placement").glob("placement-*.json"))]
            outcomes[case] = dict(selected=selected, replayed=replayed, intrinsic_labels=len(branches),
                                  placement_counts=dict(Counter(r["status"] for r in rows)),
                                  solver_success=sum(r.get("success") is True for r in rows),
                                  placement_manifest_sha256=sha((cell/"placement/manifest.json").read_bytes()))
        except Exception:
            outcomes[case] = dict(error=traceback.format_exc(), selected=None)
        run.write(case+".outcome.json", outcomes[case])
        print(case, outcomes[case], flush=True)

    if git("rev-parse", "HEAD") != commit or git("status", "--porcelain"):
        raise ValueError("code changed during comparison")
    for case, outcome in outcomes.items():
        old_scores = json.loads(pinned(cohort/case/"measurements.json", members[case+"/measurements.json"]))
        scores = {}
        for arm in ("original", "seeded-PDBFixer"):
            for phase in ("raw", "rounded"):
                key = arm+"-"+phase
                old = old_scores[key]
                scores[key] = dict(rmsd=old.get("rmsd_angstrom"), geometry=old.get("geometry", {}).get("passed"))
        if outcome["selected"] is not None:
            source = load(case)
            reference = json.loads(pinned(cohort/case/"reference.json", members[case+"/reference.json"]))
            i, j = outcome["selected"]
            placement = output/case/"placement"
            manifest = json.loads(pinned(placement/"manifest.json", outcome["placement_manifest_sha256"]))
            name = f"placement-{i:02}-{j}.json"
            selected = json.loads(pinned(placement/name, manifest["members"][name]))
            request = constraint_request(source.problem.source, source.problem.extra_constraints)

            def observations(values):
                return tuple(decode_research_record(record_bytes(o), Observation) for o in values)

            for phase in ("raw", "rounded"):
                measured = measure_common_heavy(request, HEAVY_POLICY, observations(selected[phase]), observations(reference))
                scores["source-"+phase] = dict(rmsd=measured.rmsd_angstrom, geometry=measured.geometry.passed)
        outcome["scores"] = scores
    run.write("results.json", outcomes)
    run.write("complete.json", dict(kind="source-aromatic-retrospective-comparison-v1", members=dict(run.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("root", "output", "junit", "fast_log"):
        parser.add_argument(arg, type=Path)
    run(**vars(parser.parse_args()))
