"""Frozen private ranking comparison. Write decisions before opening reference data."""
from __future__ import annotations

import argparse
import json
import math
import traceback
from pathlib import Path

from scripts.chemical_reconstruction_all20_controls import HEAVY_POLICY
from scripts.chemical_reconstruction_aromatic_comparison import sha
from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import COHORT_PIN, MASKS, pinned
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell

from dvbfixer.chemical_reconstruction.cycle_contract import (
    CycleConstructionProblem,
    compile_cycle_problem,
)
from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import SOURCE_PROFILE_SHA256, OwnedRun
from dvbfixer.chemical_reconstruction.cycle_s1_admission import compile_s1_admission
from dvbfixer.chemical_reconstruction.cycle_solve_plan import record_bytes
from dvbfixer.chemical_reconstruction.cycle_source import bind_cycle_source
from dvbfixer.chemical_reconstruction.cycle_source_intrinsic import (
    PlacementSource,
    run_source_intrinsic,
)
from dvbfixer.chemical_reconstruction.cycle_source_placement import run_source_placement
from dvbfixer.chemical_reconstruction.cycle_topology_plan import compile_cycle_topology_plan
from dvbfixer.chemical_reconstruction.heldout_scoring import measure_heavy_holdout
from dvbfixer.chemical_reconstruction.measurement import torsion_degrees
from dvbfixer.chemical_reconstruction.proposals import Candidate, GeometryPlan, Strategy
from dvbfixer.chemical_reconstruction.research_decode import decode_research_record
from dvbfixer.chemical_reconstruction.steric_ranking import compile_steric_context, score_sterics

AKI = dict(path="tests/fixtures/protein_context/scoring_followup/1AKI.pdb", chain="A",
           sha256="c75d7a689617248cdd92dc6633531d2506fb9bef1e6e21e26c8f579ae6955abb",
           targets={"PHE": "3", "TYR": "20", "TRP": "28"})
DIAGNOSIS = "4600adccd4d09166d19422ef038e691cee59665c0e28d7b0a2c3c1e492f52035"


def rank_accepted(request, rows):
    plan = GeometryPlan(request.digest, Strategy.INTERNAL, HEAVY_POLICY)
    context = compile_steric_context(request)
    target, = request.targets
    observed = {o.identity.name: o.angstrom for o in request.observations if o.identity.component == target}
    scores = {}
    for name, row in rows:
        if row["status"] != "accepted":
            continue
        additions = observations(row["raw"])
        candidate = Candidate(request.digest, plan.digest, plan.strategy, additions)
        overlap = score_sterics(request, plan, candidate, context)
        points = observed | {o.identity.name: o.angstrom for o in additions}
        chi1, chi2 = (torsion_degrees(tuple(points[a] for a in names)) for names in
                      (("N","CA","CB","CG"), ("CA","CB","CG","CD1")))
        score = overlap.sum_squared_overlap_angstrom2 + (1+math.cos(3*math.radians(chi1)))/2 + math.cos(math.radians(chi2))**2
        scores[name] = dict(total=score, chi1=chi1, chi2=chi2, overlap=overlap.sum_squared_overlap_angstrom2,
                            pairs=overlap.pair_count, objective=row["objective"], movement=row["movement"])
    baseline = min(scores, key=lambda n: (scores[n]["objective"], scores[n]["movement"], n), default=None)
    ranked = min(scores, key=lambda n: (scores[n]["total"], scores[n]["objective"], scores[n]["movement"], n), default=None)
    return dict(baseline=baseline, ranked=ranked, candidates=scores)


def rank_pool(request, directory, manifest):
    rows = ((name, json.loads(pinned(directory/name, digest))) for name, digest in sorted(manifest["members"].items())
            if name.startswith("placement-"))
    decision = rank_accepted(request, rows)
    selection = manifest["selected"]
    if decision["baseline"] != (f"placement-{selection[0]:02}-{selection[1]}.json" if selection is not None else None):
        raise ValueError("fixed pool baseline selection mismatch")
    return decision


def historical_pool(case, info):
    cell = ROOT/"aromatic-comparison-01"/case
    directory = cell/"placement"
    if not info["retrospective_recovery"]:
        manifest = json.loads(pinned(directory/"manifest.json", info["manifest_sha256"]))
    else:
        manifest = dict(kind="private-source-placement-control-v1", selected=info["selected"],
                        profile_sha256=SOURCE_PROFILE_SHA256, parent_sha256=sha((cell/"intrinsic/manifest.json").read_bytes()),
                        members={p.name:sha(p.read_bytes()) for p in directory.iterdir()})
        if sha(record_bytes(manifest)) != info["manifest_sha256"]:
            raise ValueError("post-hoc manifest mismatch")
    return directory, manifest


def run(output, prospective):
    run = OwnedRun(output)
    cohort = ROOT/"cohort-02"
    members = json.loads(pinned(cohort/"complete.json", COHORT_PIN))["members"]
    audit = json.loads(pinned(ROOT/"aromatic-comparison-01-readonly-diagnosis.json", DIAGNOSIS)) if not prospective else {}
    decisions, pools = {}, {}
    for case in (AKI["targets"] if prospective else audit):
        try:
            if prospective:
                cell = prepare_cell(AKI, dict(parent=case, state=case), MASKS[case].split("-"), None)
                problem = compile_cycle_problem(cell.request, cell.anchors)
                topology = compile_cycle_topology_plan(problem)
                source = PlacementSource(problem, cell.prepared, bind_cycle_source(problem, cell.prepared),
                                         topology, compile_s1_admission(problem, topology))
                parent, directory = output/(case+"-intrinsic"), output/(case+"-placement")
                run_source_intrinsic(source, parent)
                run_source_placement(source, parent, directory)
                manifest = json.loads((directory/"manifest.json").read_bytes())
            else:
                cell = None
                name = case+"/r1/problem.json"
                problem = decode_research_record(pinned(cohort/name, members[name]), CycleConstructionProblem)
                directory, manifest = historical_pool(case, audit[case])
            decisions[case] = rank_pool(problem.source, directory, manifest)
            decisions[case]["pool_sha256"] = sha(record_bytes(manifest))
            pools[case] = cell, problem.source, directory, manifest
        except Exception:
            decisions[case] = dict(error=traceback.format_exc())
        print(case, decisions[case].get("ranked"), decisions[case].get("error",""), flush=True)
    run.write("decisions.json", decisions)
    results = {}
    for case, (cell, request, directory, manifest) in pools.items():
        decision = decisions[case]
        if not decision["ranked"]:
            continue
        if prospective:
            ref = extract_reference(cell)
        else:
            name = case+"/reference.json"
            ref = observations(json.loads(pinned(cohort/name, members[name])))
        result = {}
        for arm in ("baseline", "ranked"):
            name = decision[arm]
            row = json.loads(pinned(directory/name, manifest["members"][name]))
            result[arm] = measure_heavy_holdout(request, observations(row["rounded"]), ref)[1]
        results[case] = result
    run.write("results.json", results)
    run.write("complete.json", dict(members=dict(run.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--prospective", action="store_true")
    run(**vars(parser.parse_args()))
