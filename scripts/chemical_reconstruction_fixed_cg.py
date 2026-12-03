"""Private single-observed-ring-atom experiment; CG never belongs to the output mask."""
from __future__ import annotations

import argparse
import json
import math
import traceback
from pathlib import Path

import numpy as np

from scripts.chemical_reconstruction_aromatic_comparison import git, sha
from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS, pinned
from scripts.chemical_reconstruction_aromatic_ranking import rank_accepted
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_packing_template_control import COHORTS
from scripts.chemical_reconstruction_tyr_seed_control import geometric_start

from dvbfixer.chemical_reconstruction.cycle_audit import measure_cycle_geometry, round_cycle_additions
from dvbfixer.chemical_reconstruction.cycle_contract import compile_cycle_problem
from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.cycle_s1_admission import compile_s1_admission
from dvbfixer.chemical_reconstruction.cycle_source import bind_cycle_source
from dvbfixer.chemical_reconstruction.cycle_source_intrinsic import PlacementSource, read_source_intrinsic
from dvbfixer.chemical_reconstruction.cycle_source_pose import SourcePose
from dvbfixer.chemical_reconstruction.cycle_source_pose_audit import audit_source_return
from dvbfixer.chemical_reconstruction.cycle_source_vectors import SourceVectors, placement_objective
from dvbfixer.chemical_reconstruction.cycle_topology_plan import compile_cycle_topology_plan
from dvbfixer.chemical_reconstruction.heldout_scoring import measure_heavy_holdout
from dvbfixer.chemical_reconstruction.template_comparison import masked_probe_source

BASE = ROOT/"aromatic-fixed-cb-01"
PIN = "23b5759bbb67c04419cf900680259743128c20acabce09fac2a642bfd1270f57"


def build_pool(case, site, prior, directory, *, intrinsic_root=BASE, ring_angles=None):
    residue, = site["targets"]
    profile = dict(parent=residue,state=residue)
    mask = MASKS[residue].removeprefix("CB-").split("-")
    parent = prepare_cell(site,profile,mask,None)
    cell = prepare_cell(site,profile,[a for a in mask if a != "CG"],None)
    cg, = (o for o in cell.request.observations if o.identity.component in cell.request.targets and o.identity.name == "CG")
    if (parent.request.digest != prior["request"] or
            tuple(o for o in cell.request.observations if o != cg) != parent.request.observations or
            cell.request.ownership.generated | {cg.identity} != parent.request.ownership.generated):
        raise ValueError("unbound single observed CG")
    masked, _ = masked_probe_source(cell.prepared,cell.request)
    problem = compile_cycle_problem(cell.request,cell.anchors)
    metadata = bind_cycle_source(problem,cell.prepared)
    base = compile_cycle_problem(parent.request,parent.anchors)
    topology = compile_cycle_topology_plan(base)
    source = PlacementSource(base,parent.prepared,bind_cycle_source(base,parent.prepared),
                             topology,compile_s1_admission(base,topology))
    branches = read_source_intrinsic(source,intrinsic_root/(case+"-intrinsic"))
    pool = OwnedRun(directory)
    if ring_angles is None:
        ring_angles = (0,30,-30,60,-60,90) if residue=="TRP" else (0,)
    rows = []
    for i,record in enumerate(branches):
        branch = record.solver
        if not (branch.success and branch.raw_audit.passed and branch.rounded_audit.passed):
            pool.write(f"intrinsic-{i}.json",dict(status="unqualified",reason=branch.reason))
            continue
        for label in (0,4):
            pose = SourcePose(parent.request,source.admission,branch,label)
            for angle in ring_angles:
                name = f"pose-{i}-{label}-{angle}.json"
                x = geometric_start(pose.context,pose,label,residue,angle,observed_cg=cg.position)
                full = pose.additions(x)
                projected, = (o for o in full if o.identity == cg.identity)
                error = math.dist(projected.position,cg.position)
                if error > 1e-10:
                    raise ValueError("rigid body missed fixed CG")
                full = tuple(cg if o.identity == cg.identity else o for o in full)
                _, findings = audit_source_return(source,branch,label,x,full,round_cycle_additions(full))
                raw = tuple(o for o in full if o.identity != cg.identity)
                rounded = round_cycle_additions(raw)
                audits = {phase:measure_cycle_geometry(problem,cell.prepared,metadata,values,phase=phase)
                          for phase,values in (("raw",raw),("rounded",rounded))}
                failures = list(findings) + [phase+"-fixed-CG-geometry" for phase,a in audits.items() if not a.passed]
                residual,_,_ = pose.vectors(SourceVectors(pose.context),x)
                pool.write(name,dict(raw=raw,rounded=rounded,x=x.tolist(),cg_residual=error,audits=audits,
                                     status="rejected" if failures else "accepted",findings=failures,
                                     objective=placement_objective(residual),movement=0.))
                rows.append((name,json.loads(pinned(directory/name,pool.members[name]))))
    manifest = dict(pool.members)
    pool.write("complete.json",dict(members=manifest))
    ranking = rank_accepted(cell.request,rows)
    return cell,dict(request=cell.request.digest,masked_sha256=sha(masked),cg=cg,
                     pool_sha256=pool.members["complete.json"],attempted=len(rows),
                     eligible=len(ranking["candidates"]),selected=ranking["ranked"])


def run(output):
    if git("status","--porcelain"):
        raise ValueError("fixed-CG comparison requires frozen revision")
    evidence = OwnedRun(output)
    members = json.loads(pinned(BASE/"complete.json",PIN))["members"]
    previous = json.loads(pinned(BASE/"decisions.json",members["decisions.json"]))
    evidence.write("snapshot.json",dict(commit=git("rev-parse","HEAD"),fixed_cb=PIN,cohorts=COHORTS))
    decisions, ready = {}, {}
    for cohort,pin in COHORTS.items():
        old = ROOT/cohort
        members = json.loads(pinned(old/"complete.json",pin))["members"]
        sites = json.loads(pinned(old/"snapshot.json",members["snapshot.json"]))["sites"]
        for case,site in sites.items():
            try:
                cell,state = build_pool(case,site,previous[case],output/case)
                decisions[case] = state
                if state["selected"]:
                    ready[case] = cell
            except Exception:
                decisions[case] = dict(error=traceback.format_exc())
    evidence.write("decisions.json",decisions)
    results = {}
    for case,cell in ready.items():
        ref = extract_reference(cell)
        results[case] = {}
        for arm, path, state in (("fixed_cg",output/case,decisions[case]),("fixed_cb",BASE/(case+"-starts"),previous[case])):
            members = json.loads(pinned(path/"complete.json",state["pool_sha256"]))["members"]
            n = state["selected"]
            values = observations(json.loads(pinned(path/n,members[n]))["rounded"])
            distal = tuple(o for o in values if o.identity.name != "CG")
            results[case][arm] = measure_heavy_holdout(cell.request,distal,ref)[1]
    evidence.write("scores.json",results)
    evidence.write("complete.json",dict(members=dict(evidence.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    run(parser.parse_args().output)
