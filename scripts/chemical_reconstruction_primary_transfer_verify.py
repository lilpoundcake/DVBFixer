"""Verify primary, local and guarded outputs without running the constructors."""
from __future__ import annotations

import argparse
import json
import math
import re
from pathlib import Path

import numpy as np

from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS,pinned
from scripts.chemical_reconstruction_aromatic_ranking import rank_accepted
from scripts.chemical_reconstruction_aromatic_union import secondary_phe_reference
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_primary_transfer import MIDPOINT_PIN, PIN

from dvbfixer.chemical_reconstruction.cycle_contract import compile_cycle_problem
from dvbfixer.chemical_reconstruction.cycle_s1_admission import compile_s1_admission
from dvbfixer.chemical_reconstruction.cycle_source import bind_cycle_source
from dvbfixer.chemical_reconstruction.cycle_source_intrinsic import PlacementSource,read_source_intrinsic
from dvbfixer.chemical_reconstruction.cycle_source_pose_audit import audit_source_return
from dvbfixer.chemical_reconstruction.steric_ranking import compile_steric_context
from dvbfixer.chemical_reconstruction.cycle_topology_plan import compile_cycle_topology_plan
from dvbfixer.chemical_reconstruction.measurement import torsion_degrees


def read_pool(path,pin):
    files = json.loads(pinned(path/"complete.json",pin))["members"]
    return {n:json.loads(pinned(path/n,h)) for n,h in files.items()}


def verify(output,pin):
    members = read_pool(output,pin)
    states,scores = members["decisions.json"],members["scores.json"]
    snapshot = members["snapshot.json"]
    midpoint = snapshot["ledger_sha256"] == MIDPOINT_PIN
    folder, source_pin = ("physical-primary-sources-05",MIDPOINT_PIN) if midpoint else ("physical-primary-sources-04",PIN)
    ledger = json.loads(pinned(ROOT/folder/"final.json",source_pin))
    if snapshot["ledger_sha256"] != source_pin or snapshot["ledger"] != ledger or states.keys()!=ledger.keys():
        raise ValueError("enrollment mismatch")
    checked = set()
    for case,entry in ledger.items():
        state = states[case]
        if not entry.get("admitted"):
            if state != {"excluded":entry["error"]}:
                raise ValueError("exclusion drift")
            continue
        if "error" in state:
            continue
        site = entry["site"]
        residue, = site["targets"]
        cell = prepare_cell(site,dict(parent=residue,state=residue),MASKS[residue].split("-"),None)
        base = read_pool(output/(case+"-base"),state["base_pin"])
        label = rank_accepted(cell.request,base.items())["ranked"]
        if label != state["primary"]:
            raise ValueError("primary drift")
        if label is None:
            continue
        local = state["search"]
        rows = read_pool(output/(case+"-local"),local["pool_sha256"])
        zero = "chi1-+0.json"
        if any(rows[zero][k]!=base[label][k] for k in ("raw","rounded","x")):
            raise ValueError("original identity mismatch")
        decision = rank_accepted(cell.request,rows.items())
        proposal = decision["ranked"]
        if proposal!=local["selected"] or set(decision["candidates"])!=set(local["eligible"]):
            raise ValueError("local selection mismatch")
        pr = compile_cycle_problem(cell.request,cell.anchors)
        plan = compile_cycle_topology_plan(pr)
        source = PlacementSource(pr,cell.prepared,bind_cycle_source(pr,cell.prepared),plan,compile_s1_admission(pr,plan))
        intrinsic = output/(case+"-intrinsic")
        pinned(intrinsic/"manifest.json",state["intrinsic_pin"])
        match = re.fullmatch(re.escape(case)+r"-(\d+)-([0-7])-geometric(?:-ring[+-]\d+)?\.json",label)
        if match is None:
            raise ValueError("invalid parent label")
        branch,seed = map(int,match.groups())
        solver = read_source_intrinsic(source,intrinsic)[branch].solver
        expected = dict(original=zero,local=proposal)
        if midpoint:
            mid = read_pool(output/(case+"-midpoint"),state["midpoint"]["pool_sha256"])
            half = float(proposal[5:-5])/2
            name = f"chi1-{half:+g}.json"
            if set(mid)!={zero,name} or any(rows[n]!=mid[n] for n in mid.keys() & rows.keys()):
                raise ValueError("half-step member mismatch")
            rows.update(mid)
            if mid[name]["status"]=="accepted":
                expected["midpoint"] = name
        fixed_chi = {o.identity.name:o.position for o in cell.request.observations if o.identity.component in cell.request.targets}
        def chi(row):
            points = fixed_chi | {o.identity.name:o.position for o in observations(row["raw"])}
            return torsion_degrees(tuple(points[n] for n in ("N","CA","CB","CG")))
        for n,row in rows.items():
            if abs(math.remainder(chi(row)-chi(rows[zero])-float(n[5:-5]),360))>1e-8:
                raise ValueError("offset drift: "+n)
            _,findings = audit_source_return(source,solver,seed,np.asarray(row["x"]),observations(row["raw"]),
                                              observations(row["rounded"]))
            if set(findings)!=set(row["findings"]) or bool(findings)!=(row["status"]=="rejected"):
                raise ValueError("audit drift: "+n)
        choices = state["choices"]
        if not midpoint:
            pairs = [(a,b,r) for a,b,r in compile_steric_context(cell.request).pairs if a.component!=b.component]
            fixed = {o.identity:o.position for o in cell.request.observations}
            well = {}
            for n in {zero,proposal}:
                xyz = fixed | {o.identity:o.position for o in observations(rows[n]["raw"])}
                sixth = [(r/math.dist(xyz[a],xyz[b]))**6 for a,b,r in pairs]
                well[n] = math.fsum(x*(x-2) for x in sixth)
                if not math.isclose(well[n],choices["contacts"][n]["well"],rel_tol=1e-12,abs_tol=1e-12):
                    raise ValueError("well mismatch")
            expected["guarded"] = proposal if well[proposal]<well[zero] else zero
        if scores[case].keys()!=expected.keys():
            raise ValueError("scored arm mismatch")
        ref = extract_reference(cell)
        refs = [ref,secondary_phe_reference(ref)] if residue in {"PHE","TYR"} else [ref]
        for arm,n in expected.items():
            if choices[arm]!=n:
                raise ValueError("guarded assignment mismatch")
            atoms = observations(rows[n]["rounded"])
            rmsds = []
            for assignment in refs:
                target = {o.identity:o.position for o in assignment}
                if len(atoms)!=len(target) or {a.identity for a in atoms}!=target.keys():
                    raise ValueError("mask mismatch")
                rmsds.append(math.sqrt(math.fsum(math.dist(a.position,target[a.identity])**2 for a in atoms)/len(atoms)))
            for key,v in (("exact",rmsds[0]),("physical",min(rmsds))):
                if not math.isclose(v,scores[case][arm][key],rel_tol=0,abs_tol=1e-12):
                    raise ValueError("RMSD mismatch")
        checked.add(case)
    if checked!=scores.keys():
        raise ValueError("scored denominator mismatch")
    print(f"Verified {len(checked)} scored sites from {len(ledger)} slots.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("pin")
    verify(**vars(parser.parse_args()))
