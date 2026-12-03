"""Private post-selection local χ1 search about a frozen whole-sidechain pose."""
from __future__ import annotations

import argparse
import json
import re
import traceback
from pathlib import Path

import numpy as np

from scripts.chemical_reconstruction_aromatic_comparison import git, sha
from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS,pinned
from scripts.chemical_reconstruction_aromatic_ranking import rank_accepted
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_distal_planes import load
from scripts.chemical_reconstruction_packing_template_control import COHORTS
from scripts.chemical_reconstruction_tyr_seed_control import geometric_start

from dvbfixer.chemical_reconstruction.cycle_audit import round_cycle_additions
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

CONTROL = {"phenyl-name-replica-whole-01":"6864d42a80a6ea3bae6691dc7f80259de4d49060dec37663c8b579f3ced7aa01"}


def build_local(cell,residue,case,label,original,intrinsic_dir,out,*,offsets=(0,-30,-15,15,30),ring_offsets=(0,),
                trp_bend=None):
    match = re.fullmatch(re.escape(case)+r"-(\d+)-(\d+)-geometric(?:-ring([+-]\d+))?\.json",label)
    if not match or original["status"]!="accepted":
        raise ValueError("unrecognized historical geometric selection")
    branch_number,seed,theta = match.groups()
    seed = int(seed)
    problem = compile_cycle_problem(cell.request,cell.anchors)
    topology = compile_cycle_topology_plan(problem)
    source = PlacementSource(problem,cell.prepared,bind_cycle_source(problem,cell.prepared),
                             topology,compile_s1_admission(problem,topology))
    branch = read_source_intrinsic(source,intrinsic_dir)[int(branch_number)].solver
    pose = SourcePose(cell.request,source.admission,branch,seed)
    pool,rows = OwnedRun(out),{}
    for angle,ring in ((a,r) for a in offsets for r in ring_offsets):
        if trp_bend is not None and angle==0 and ring==0:
            control = geometric_start(pose.context,pose,seed,residue,int(theta or 0))
            if control.tolist()!=original["x"]:
                raise ValueError("unmodified TRP start changed")
        x = geometric_start(pose.context,pose,seed,residue,int(theta or 0)+ring,chi1_offset=angle,trp_bend=trp_bend)
        raw = pose.additions(x)
        rounded = round_cycle_additions(raw)
        if trp_bend is None and angle==0 and ring==0 and (raw!=observations(original["raw"]) or rounded!=observations(original["rounded"])
                         or x.tolist()!=original["x"]):
            raise ValueError("zero-offset pose changed")
        audits,findings = audit_source_return(source,branch,seed,x,raw,rounded)
        residual,_,_ = pose.vectors(SourceVectors(pose.context),x)
        suffix = f"-ring{ring:+g}" if ring else ""
        name = f"chi1-{angle:+g}{suffix}.json"
        baseline = observations(original["raw"])
        if any(o.position!=b.position for o,b in zip(raw,baseline,strict=True) if o.identity.name=="CB"):
            raise ValueError("local rotation moved CB")
        movement = float(np.linalg.norm(np.array([o.position for o in raw])-[o.position for o in baseline]))
        pool.write(name,dict(x=x.tolist(),raw=raw,rounded=rounded,audits=audits,findings=findings,
                             status="rejected" if findings else "accepted",movement=movement,
                             objective=placement_objective(residual)))
        rows[name] = json.loads(pinned(out/name,pool.members[name]))
    pool.write("complete.json",dict(members=dict(pool.members)))
    decision = rank_accepted(cell.request,rows.items())
    return dict(selected=decision["ranked"],eligible=list(decision["candidates"]),
                previous=label,pool_sha256=pool.members["complete.json"])


def run(output,control):
    if git("status","--porcelain"):
        raise ValueError("local chi1 experiment requires clean revision")
    cohorts = CONTROL if control else COHORTS
    evidence = OwnedRun(output)
    evidence.write("snapshot.json",dict(commit=git("rev-parse","HEAD"),control=control,cohorts=cohorts))
    states,ready = {},{}
    for folder,pin in cohorts.items():
        base = ROOT/folder
        snapshot,old = (load(base,pin,n) for n in ("snapshot.json","decisions.json"))
        sites = {k:e["site"] for k,e in snapshot["ledger"].items() if e.get("admitted")} if control else snapshot["sites"]
        for case,site in sites.items():
            try:
                residue, = site["targets"]
                cell = prepare_cell(site,dict(parent=residue,state=residue),MASKS[residue].split("-"),None)
                previous = old[case]
                label = previous["selected"] if control else previous["choices"]["frozen"]
                path = base/(case if control else case+"-starts")
                original = load(path,previous["pool_sha256"],label)
                intrinsic = base/(case+"-intrinsic")
                if control:
                    pinned(intrinsic/"manifest.json",previous["intrinsic_sha256"])
                states[case] = build_local(cell,residue,case,label,original,intrinsic,output/case)
                ready[case] = cell
            except Exception:
                states[case] = dict(error=traceback.format_exc())
    evidence.write("decisions.json",states)
    scores = {}
    for case,cell in ready.items():
        state = states[case]
        ref = extract_reference(cell)
        values = {n:measure_heavy_holdout(cell.request,observations(
            load(output/case,state["pool_sha256"],n)["rounded"]),ref)[1] for n in state["eligible"]}
        scores[case] = dict(original=values["chi1-+0.json"],selected=values[state["selected"]],best=min(values.values()))
    evidence.write("scores.json",scores)
    evidence.write("complete.json",dict(members=dict(evidence.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--control",action="store_true")
    run(**vars(parser.parse_args()))
