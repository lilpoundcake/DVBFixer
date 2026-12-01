"""Read-only post hoc analysis of comparison-01. No starts or solver calls."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_comparison import REVIEW_PIN, sha
from scripts.chemical_reconstruction_aromatic_inputs import COHORT_PIN, S0_PIN, pinned

from dvbfixer.chemical_reconstruction.contracts import Observation
from dvbfixer.chemical_reconstruction.cycle_contract import CycleConstructionProblem
from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import SOURCE_PROFILE_SHA256
from dvbfixer.chemical_reconstruction.cycle_s1_contract import S1Admission
from dvbfixer.chemical_reconstruction.cycle_solve_plan import record_bytes
from dvbfixer.chemical_reconstruction.cycle_source import CycleSourceMetadata
from dvbfixer.chemical_reconstruction.cycle_source_intrinsic import (
    PlacementSource,
    read_source_intrinsic,
)
from dvbfixer.chemical_reconstruction.cycle_source_placement_readback import verify_placement
from dvbfixer.chemical_reconstruction.cycle_topology_plan import CycleTopologyPlan
from dvbfixer.chemical_reconstruction.heldout_scoring import measure_heavy_holdout
from dvbfixer.chemical_reconstruction.research_decode import decode_research_record

ROOT = Path("tmp/chemical-reconstruction-cycle-solver-v1")
COMPLETION = "e850cf713c2cfc013d926985d96893ea44c19b3126eeeae0d5f574a093ac428b"


def observations(items):
    return tuple(decode_research_record(record_bytes(o), Observation) for o in items)


def tyr_failure(row):
    raw = row["audits"]["raw"]
    steps = row["iterations"]
    # Parameters mix translation, rotation and flexible coordinates: report
    # changes separately rather than interpreting their joint norm as Å.
    before = steps[-2][0] if len(steps) >= 2 else row["start"]
    last = steps[-1][0] if steps else row["start"]
    failed = [dict(atoms="-".join(a["name"] for a in t["atoms"]), kind=t["kind"],
                   value=t["value"], lower=t["lower"], upper=t["upper"], unit=t["unit"])
              for t in raw["terms"] if not t["passed"]]
    return dict(status=row["solver_status"], message=row["message"], nit=row["nit"], checkpoints=len(steps),
                last_step_translation_A=math.dist(before[:3], last[:3]),
                last_step_rotvec_rad=math.dist(before[3:6], last[3:6]),
                last_step_flexible_max_A=max(math.dist(before[i:i+3], last[i:i+3]) for i in range(6,len(last),3)),
                last_checkpoint_equals_return=last == row["x"], failed_terms=failed,
                overlaps=raw["severe_overlap_pairs"], global_l=raw["global_l_status"],
                initial_min_hard=min(row["start_active"]), final_min_hard=min(row["active"]))


def diagnose(root):
    old, cohort = root/"aromatic-comparison-01", root/"cohort-02"
    review, s0 = root/"aromatic-placement-inputs-01", root/"topology-s0/controls-01"
    sealed = json.loads(pinned(old/"complete.json", COMPLETION))["members"]
    results = json.loads(pinned(old/"results.json", sealed["results.json"]))
    members = json.loads(pinned(cohort/"complete.json", COHORT_PIN))["members"]
    reviewed = json.loads(pinned(review/"manifest.json", REVIEW_PIN))["members"]
    plans = {r["id"]: r.get("plan_digest") for r in json.loads(pinned(s0/"summary.json", S0_PIN))["controls"]}
    report = {}
    for case, outcome in results.items():
        def member(name, case=case):
            return pinned(cohort/case/name, members[f"{case}/{name}"])

        problem = decode_research_record(member("r1/problem.json"), CycleConstructionProblem)
        metadata = decode_research_record(member("r1/metadata.json"), CycleSourceMetadata)
        topology = decode_research_record((s0/(case+".json")).read_bytes(), CycleTopologyPlan)
        if topology.digest != plans[case]:
            raise ValueError("topology binding")
        name = case+".admission.json"
        admission = decode_research_record(pinned(review/name, reviewed[name]), S1Admission)
        source = PlacementSource(problem, member("prepared.pdb"), metadata, topology, admission)
        parent, directory = old/case/"intrinsic", old/case/"placement"
        branches = read_source_intrinsic(source, parent)
        parent_hash = sha((parent/"manifest.json").read_bytes())
        recovered = "error" in outcome
        if recovered:
            if not case.startswith("2CI2-TRP-") or (directory/"manifest.json").exists():
                raise ValueError("unexpected recovery input")
            # Original run never published this manifest. Hash current bytes,
            # derive a candidate selection without reference, then verify every
            # claim before scoring. Never write into the frozen directory.
            files = {p.name: sha(p.read_bytes()) for p in directory.iterdir()}
            ranks = []
            for name in sorted(n for n in files if n.startswith("placement-")):
                row = json.loads(pinned(directory/name, files[name]))
                if row["status"] == "accepted":
                    _, intrinsic_index, _ = Path(name).stem.split("-")
                    ranks.append((row["objective"], row["movement"], int(intrinsic_index), row["index"]))
            manifest = dict(kind="private-source-placement-control-v1", parent_sha256=parent_hash,
                            profile_sha256=SOURCE_PROFILE_SHA256, members=files,
                            selected=min(ranks)[2:] if ranks else None)
        else:
            manifest = json.loads(pinned(directory/"manifest.json", outcome["placement_manifest_sha256"]))
        selected = verify_placement(source, branches, directory, manifest, parent_hash)
        reference = observations(json.loads(member("reference.json")))
        cell = dict(selected=selected, retrospective_recovery=recovered, accepted={}, rejected_tyr={},
                    manifest_sha256=sha(record_bytes(manifest)))
        for i in range(len(branches)):
            for j in range(8):
                name = f"placement-{i:02}-{j}.json"
                row = json.loads(pinned(directory/name, manifest["members"][name]))
                label = f"{i}:{j}"
                if row["status"] == "accepted":
                    cell["accepted"][label] = {phase: measure_heavy_holdout(problem.source, observations(row[phase]),
                                                reference)[1] for phase in ("raw", "rounded")}
                elif selected is None and "-TYR-" in case:
                    cell["rejected_tyr"][label] = tyr_failure(row)
        report[case] = cell
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT/"aromatic-comparison-01-readonly-diagnosis.json",
                        help="New diagnostic JSON path (existing files are never replaced)")
    output = parser.parse_args().output
    if output.exists():
        parser.error("output already exists")
    report = diagnose(ROOT)
    with output.open("xb") as stream:
        stream.write(record_bytes(report))
