"""Private planar aromatic fit with the measured CG/CD1 edge fixed."""
from __future__ import annotations

import argparse
import json
import traceback
from pathlib import Path
from statistics import median

import numpy as np
from scipy.optimize import least_squares

from scripts.chemical_reconstruction_aromatic_comparison import git, sha
from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS, pinned
from scripts.chemical_reconstruction_aromatic_ranking import rank_accepted
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_fixed_cg import BASE, COHORTS, PIN
from scripts.chemical_reconstruction_tyr_seed_control import unit

from dvbfixer.chemical_reconstruction.contracts import Observation, Unit
from dvbfixer.chemical_reconstruction.cycle_audit import measure_cycle_geometry, round_cycle_additions
from dvbfixer.chemical_reconstruction.cycle_contract import compile_cycle_problem
from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.cycle_s1_admission import compile_s1_admission
from dvbfixer.chemical_reconstruction.cycle_s1_shape import audit_planar_embedding
from dvbfixer.chemical_reconstruction.cycle_source import bind_cycle_source
from dvbfixer.chemical_reconstruction.cycle_source_intrinsic import PlacementSource, read_source_intrinsic
from dvbfixer.chemical_reconstruction.cycle_topology_plan import compile_cycle_topology_plan
from dvbfixer.chemical_reconstruction.heldout_scoring import measure_heavy_holdout
from dvbfixer.chemical_reconstruction.projection_geometry import observed_frame
from dvbfixer.chemical_reconstruction.template_comparison import masked_probe_source

CG = ROOT/"aromatic-fixed-cg-01"
CG_PIN = "85cce45b8b204bbd56d277cc9b1c48d150554bf976caa786ee9144d137cc936a"


def fit_edge(xy, length, *, axial_scale=False):
    """First two rows are the fixed ring anchors. Only later rows are variable."""
    axis = unit(xy[1]-xy[0])
    basis = np.array([axis, [-axis[1],axis[0]]])
    local = (xy-xy[0]) @ basis.T
    anchors = np.array([[0.,0.],[length,0.]])
    if axial_scale:
        points = local.copy()
        points[:,0] *= length/local[1,0]
        points[:2] = anchors
        return None, points, local, basis
    i,j = np.triu_indices(len(xy),1)
    desired = np.linalg.norm(local[i]-local[j],axis=1)

    def residual(x):
        points = np.vstack((anchors,x.reshape(-1,2)))
        return np.linalg.norm(points[i]-points[j],axis=1)-desired

    result = least_squares(residual,local[2:].ravel(),method="trf",max_nfev=200,
                           ftol=1e-10, xtol=1e-10, gtol=1e-10)
    return result, np.vstack((anchors,result.x.reshape(-1,2))), local, basis


def build(case,site,prior,parent_digest,directory, *, intrinsic_root=BASE, axial_scale=False, second="CD1",
          plane_offsets=(0,)):
    residue, = site["targets"]
    profile = dict(parent=residue,state=residue)
    mask = MASKS[residue].split("-")[1:]
    parent = prepare_cell(site,profile,mask,None)
    if second not in mask or second not in {"CD1","CE2","CZ","CH2"}:
        raise ValueError("unqualified second ring anchor")
    anchors = ("CG", second)
    cell = prepare_cell(site,profile,[a for a in mask if a not in anchors],None)
    request = cell.request
    observed = {o.identity.name:o for o in request.observations if o.identity.component in request.targets}
    fixed_edge = {observed[n].identity for n in anchors}
    if (parent.request.digest != parent_digest or
            parent.request.ownership.generated != request.ownership.generated | fixed_edge or
            tuple(o for o in request.observations if o.identity not in fixed_edge) != parent.request.observations):
        raise ValueError("two-anchor source binding")
    masked,_ = masked_probe_source(cell.prepared,request)
    problem = compile_cycle_problem(request,cell.anchors)
    metadata = bind_cycle_source(problem,cell.prepared)
    base = compile_cycle_problem(parent.request,parent.anchors)
    topo = compile_cycle_topology_plan(base)
    source = PlacementSource(base,parent.prepared,bind_cycle_source(base,parent.prepared),topo,compile_s1_admission(base,topo))
    branches = read_source_intrinsic(source,intrinsic_root/(case+"-intrinsic"))
    intrinsic = source.admission.intrinsic
    ring = [a.identity.name for a in intrinsic.atoms]
    names = list(anchors) + [n for n in ring if n not in anchors]
    if residue == "TYR":
        names.append("OH")
    cg,tip,cb = (np.array(observed[n].position) for n in (*anchors,"CB"))
    axis = unit(tip-cg)
    perp = unit(cb-cg-axis*((cb-cg)@axis))
    anchor_frame = np.array(observed_frame(request,cell.anchors))
    scale = median(m.target for m in intrinsic.metrics if m.kind=="bond")
    elements = {a.identity:a.element for a in source.admission.context.atoms}
    pool, rows = OwnedRun(directory), []
    for i,rec in enumerate(branches):
        branch = rec.solver
        if not (branch.success and branch.raw_audit.passed and branch.rounded_audit.passed):
            pool.write(f"intrinsic-{i}.json",dict(status="unqualified",reason=branch.reason))
            continue
        q = dict(zip(ring,np.asarray(branch.raw),strict=True))
        if residue == "TYR":
            bond, = (m.target for m in problem.coverage.metrics if m.kind=="bond" and
                     {a.name for a in m.atoms}=={"OH","CZ"})
            q["OH"] = q["CZ"]-bond*unit(unit(q["CE1"]-q["CZ"])+unit(q["CE2"]-q["CZ"]))
        result,points,start,basis = fit_edge(np.array([q[n] for n in names]),np.linalg.norm(tip-cg),
                                             axial_scale=axial_scale)
        if result is None:
            left,right = np.triu_indices(len(start),1)
            delta = np.linalg.norm(points[left]-points[right],axis=1)-np.linalg.norm(start[left]-start[right],axis=1)
            objective = float(delta@delta)
            solver = None
        else:
            objective = float(2*result.cost)
            solver = dict(success=result.success,message=result.message,nfev=result.nfev)
        for sign,offset in ((s,d) for s in (-1,1) for d in plane_offsets):
            radial = perp
            if offset:
                angle = np.deg2rad(offset)
                radial = np.cos(angle)*perp + np.sin(angle)*np.cross(axis,perp)
            frame = np.array([axis,sign*radial])
            xyz = dict(zip(names,cg+points@frame,strict=True))
            raw = tuple(Observation(a,elements[a],tuple(map(float,xyz[a.name])),Unit.ANGSTROM)
                        for a in sorted(request.ownership.generated))
            rounded = round_cycle_additions(raw)
            findings = ["solver-failure"] if solver and not solver["success"] else []
            audits = {}
            for phase,values in (("raw",raw),("rounded",rounded)):
                audit = measure_cycle_geometry(problem,cell.prepared,metadata,values,phase=phase)
                coords = {o.identity.name:o.position for o in values} | {"CG":cg,second:tip}
                body = np.array([coords[n] for n in ring])-cg
                plane = body@frame.T@basis
                shape = audit_planar_embedding(intrinsic.block,intrinsic.embeddings[branch.candidate],
                    tuple(map(tuple,plane.tolist())),scale=scale,orientation=branch.orientation,exact_contact=True)
                audits[phase] = dict(geometry=audit,shape=shape)
                if not audit.passed or not shape.passed or max(abs(body@np.cross(*frame))) > .05:
                    findings.append(phase+"-geometry-or-shape")
                local = (np.array([o.position for o in values])-observed["CA"].position)@anchor_frame.T
                if np.max(abs(local)) > 8:
                    findings.append(phase+"-cube")
            suffix = f"-rot{offset}" if offset else ""
            name = f"edge-{i}-{sign}{suffix}.json"
            pool.write(name,dict(raw=raw,rounded=rounded,audits=audits,findings=findings,
                status="rejected" if findings else "accepted",objective=objective,
                movement=float(np.linalg.norm(points[2:]-start[2:])),solver=solver))
            rows.append((name,json.loads(pinned(directory/name,pool.members[name]))))
    pool.write("complete.json",dict(members=dict(pool.members)))
    decision = rank_accepted(request,rows)
    return cell,dict(selected=decision["ranked"],eligible=len(decision["candidates"]),attempted=len(rows),
                     pool_sha256=pool.members["complete.json"],masked_sha256=sha(masked),
                     request=request.digest,prior=prior["selected"] if prior else None)


def run(output):
    if git("status","--porcelain"):
        raise ValueError("two-anchor comparison requires clean revision")
    evidence = OwnedRun(output)
    evidence.write("snapshot.json",dict(commit=git("rev-parse","HEAD"),cohorts=COHORTS,fixed_cb=PIN,fixed_cg=CG_PIN))
    def decisions(path,pin):
        members = json.loads(pinned(path/"complete.json",pin))["members"]
        return json.loads(pinned(path/"decisions.json",members["decisions.json"]))
    cb,cg = decisions(BASE,PIN),decisions(CG,CG_PIN)
    states,ready = {},{}
    for cohort,pin in COHORTS.items():
        old = ROOT/cohort
        members = json.loads(pinned(old/"complete.json",pin))["members"]
        sites = json.loads(pinned(old/"snapshot.json",members["snapshot.json"]))["sites"]
        for case,site in sites.items():
            try:
                cell,state = build(case,site,cg[case],cb[case]["request"],output/case)
                states[case] = state
                if state["selected"]:
                    ready[case] = cell
            except Exception:
                states[case] = dict(error=traceback.format_exc())
    evidence.write("decisions.json",states)
    scores = {}
    for case,cell in ready.items():
        reference = extract_reference(cell)
        scores[case] = {}
        for arm,path,state in (("edge",output/case,states[case]),("cg",CG/case,cg[case])):
            members = json.loads(pinned(path/"complete.json",state["pool_sha256"]))["members"]
            name = state["selected"]
            values = observations(json.loads(pinned(path/name,members[name]))["rounded"])
            distal = tuple(o for o in values if o.identity.name != "CD1")
            scores[case][arm] = measure_heavy_holdout(cell.request,distal,reference)[1]
    evidence.write("scores.json",scores)
    evidence.write("complete.json",dict(members=dict(evidence.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    run(parser.parse_args().output)
