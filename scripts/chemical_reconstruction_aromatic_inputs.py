"""Reopen eight frozen source inputs; export known-context and scalar metadata only."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

from dvbfixer.chemical_reconstruction.cycle_contract import CycleConstructionProblem
from dvbfixer.chemical_reconstruction.cycle_ft1_audit import audit_ft1_plan
from dvbfixer.chemical_reconstruction.cycle_ft1_contract import FT1FamilyPlan
from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.cycle_ft1_plan import compile_ft1_plan
from dvbfixer.chemical_reconstruction.cycle_s1_admission import (
    audit_s1_admission,
    compile_s1_admission,
)
from dvbfixer.chemical_reconstruction.cycle_s1_contract import S1Admission
from dvbfixer.chemical_reconstruction.cycle_s1_intrinsic_contract import source_intrinsic_problem
from dvbfixer.chemical_reconstruction.cycle_source import CycleSourceMetadata, audit_cycle_source
from dvbfixer.chemical_reconstruction.cycle_topology_plan import CycleTopologyPlan
from dvbfixer.chemical_reconstruction.projection_geometry import observed_frame
from dvbfixer.chemical_reconstruction.research_decode import decode_research_record

COHORT_PIN = "ec200678bf22a7a52bcfa956607aefc0f3165a53bf62a8e4422e054f5c270f4b"
S0_PIN = "b046c65840dfa7033d6409f038a629bb093a9db913e94b12869b2e2ab3d4c1bd"
MASKS = {
    "PHE": "CB-CG-CD1-CD2-CE1-CE2-CZ",
    "TYR": "CB-CG-CD1-CD2-CE1-CE2-CZ-OH",
    "TRP": "CB-CG-CD1-CD2-NE1-CE2-CE3-CZ2-CZ3-CH2",
}


def pinned(path, digest):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f"input digest mismatch: {path.name}")
    return data


def inspect_cell(case, resname, cell, s0, members, topology_digest, output):
    def member(name):
        return pinned(cell/name, members[f"{case}/{name}"])

    original = member("original.pdb")
    prepared = member("prepared.pdb")
    problem = decode_research_record(member("r1/problem.json"), CycleConstructionProblem)
    metadata = decode_research_record(member("r1/metadata.json"), CycleSourceMetadata)
    audit_cycle_source(problem, prepared, metadata)
    topology = decode_research_record((s0/f"{case}.json").read_bytes(), CycleTopologyPlan)
    if topology.digest != topology_digest:
        raise ValueError(f"S0 plan digest mismatch: {case}")
    observed_frame(problem.source, problem.anchors)
    wanted = set(MASKS[resname].split("-"))
    target, = problem.source.targets
    if (dict(metadata.residue_names)[target] != resname or
            {a.name for a in problem.coverage.variables} != wanted or
            any(a.component != target for a in problem.coverage.variables)):
        raise ValueError(f"target or mask mismatch: {case}")
    admitted = compile_s1_admission(problem, topology)
    name = case+".admission.json"
    output.write(name, admitted)
    saved = decode_research_record((output.path/name).read_bytes(), S1Admission)
    audit_s1_admission(problem, topology, saved)
    row = dict(id=case, target=target, mask=sorted(wanted), status=saved.status, reasons=saved.reasons,
               original_sha256=hashlib.sha256(original).hexdigest(), prepared_sha256=metadata.source_sha256,
               masked_sha256=metadata.masked_sha256, admission_file=name, execution_ready=False)
    if saved.context is None or saved.intrinsic is None:
        return row
    context = saved.context
    intrinsic = source_intrinsic_problem(saved.intrinsic)
    tree = compile_ft1_plan(intrinsic)
    name = case+".ft1.json"
    output.write(name, tree)
    audit_ft1_plan(intrinsic, decode_research_record((output.path/name).read_bytes(), FT1FamilyPlan))
    ring = {a.identity for a in saved.intrinsic.atoms}
    flexible = set(context.generated)-ring
    if {a.name for a in flexible} != ({"CB", "OH"} if resname == "TYR" else {"CB"}):
        raise ValueError("unexpected whole-sidechain ring partition")
    return dict(row, tree_file=name, ring=sorted(a.name for a in ring), flexible=sorted(a.name for a in flexible),
                anchors=[a.name for a in context.anchors], observations=len(context.observations),
                connections=len(context.connections), unassessed_context=len(context.unassessed_context),
                bonds=sum(m.kind == "bond" for m in context.metrics), angles=sum(m.kind == "angle" for m in context.metrics),
                constraints=len(context.constraints), separation_pairs=len(context.separation_pairs),
                residuals=sum(t.residual_count for t in context.coverage),
                hard_rows=sum(t.inequality_count for t in context.coverage if t.placement == "source-dependent")
                + 6*len(context.generated), intrinsic_labels=len(tree.labels),
                tree_labels=sum(label.status == "tree-metadata-only" for label in tree.labels),
                accepted_bodies=0)


def run(root, directory):
    cohort, s0 = root/"cohort-02", root/"topology-s0/controls-01"
    members = json.loads(pinned(cohort/"complete.json", COHORT_PIN))["members"]
    plans = {r["id"]: r.get("plan_digest") for r in json.loads(pinned(s0/"summary.json", S0_PIN))["controls"]}
    output = OwnedRun(directory)
    rows = []
    for pdb in ("1TIM", "1CRN", "2CI2"):
        for parent, mask in MASKS.items():
            case = f"{pdb}-{parent}-{mask}"
            if pdb == "1CRN" and parent == "TRP":
                if plans[case] is not None:
                    raise ValueError("absent TRP unexpectedly has a plan")
                continue
            row = inspect_cell(case, parent, cohort/case, s0, members, plans[case], output)
            rows.append(row)
            print(case, row["status"], row.get("tree_labels"), flush=True)
    output.write("summary.json", dict(kind="aromatic-placement-input-review-v1", rows=rows,
                 absent="1CRN-TRP", cohort_pin=COHORT_PIN, s0_summary_pin=S0_PIN))
    output.write("manifest.json", dict(kind="aromatic-placement-input-review-v1", members=dict(output.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("historical_root", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.historical_root, args.output)
