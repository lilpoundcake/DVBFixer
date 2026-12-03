"""Recheck fixed-CB decisions, geometry, observed motion and paired RMSD."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from dataclasses import asdict
from pathlib import Path

import numpy as np

from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS, pinned
from scripts.chemical_reconstruction_aromatic_ranking import rank_accepted
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_packing_template_control import COHORTS

from dvbfixer.chemical_reconstruction.cycle_contract import compile_cycle_problem
from dvbfixer.chemical_reconstruction.cycle_s1_admission import compile_s1_admission
from dvbfixer.chemical_reconstruction.cycle_source import bind_cycle_source
from dvbfixer.chemical_reconstruction.cycle_source_intrinsic import PlacementSource, read_source_intrinsic
from dvbfixer.chemical_reconstruction.cycle_source_pose_audit import audit_source_return
from dvbfixer.chemical_reconstruction.cycle_topology_plan import compile_cycle_topology_plan
from dvbfixer.chemical_reconstruction.template_comparison import masked_probe_source


def verify(output, pin):
    members = json.loads(pinned(output/"complete.json",pin))["members"]
    decisions = json.loads(pinned(output/"decisions.json",members["decisions.json"]))
    scores = json.loads(pinned(output/"scores.json",members["scores.json"]))
    enrolled, scored = set(), set()
    for cohort,previous_pin in COHORTS.items():
        old = ROOT/cohort
        previous = json.loads(pinned(old/"complete.json",previous_pin))["members"]
        sites = json.loads(pinned(old/"snapshot.json",previous["snapshot.json"]))["sites"]
        prior = json.loads(pinned(old/"decisions.json",previous["decisions.json"]))
        for case,site in sites.items():
            enrolled.add(case)
            state = decisions[case]
            if "pool_sha256" not in state:
                if not state.get("error"):
                    raise ValueError("unexplained missing pool: "+case)
                continue
            residue, = site["targets"]
            mask = MASKS[residue].removeprefix("CB-").split("-")
            cell = prepare_cell(site,dict(parent=residue,state=residue),mask,None)
            masked, _ = masked_probe_source(cell.prepared,cell.request)
            if (cell.request.digest != state["request"] or
                    hashlib.sha256(masked).hexdigest() != state["masked_sha256"]):
                raise ValueError("fixed-source transport mismatch: "+case)
            path = output/(case+"-starts")
            pool = json.loads(pinned(path/"complete.json",state["pool_sha256"]))["members"]
            rows = {n:json.loads(pinned(path/n,h)) for n,h in pool.items()}
            ranking = rank_accepted(cell.request, rows.items())
            n = ranking["ranked"]
            if (n,len(ranking["candidates"])) != (state["selected"],state["eligible"]):
                raise ValueError("pool decision mismatch: "+case)
            if n is None:
                continue
            row = rows[n]
            branch, label = map(int,n.removeprefix(case+"-").split("-")[:2])
            problem = compile_cycle_problem(cell.request,cell.anchors)
            topo = compile_cycle_topology_plan(problem)
            source = PlacementSource(problem,cell.prepared,bind_cycle_source(problem,cell.prepared),
                                     topo,compile_s1_admission(problem,topo))
            record = read_source_intrinsic(source,output/(case+"-intrinsic"))[branch]
            phases = {t:observations(row[t]) for t in ("raw","rounded")}
            _, findings = audit_source_return(source,record.solver,label,np.array(row["x"]),
                                              phases["raw"],phases["rounded"])
            if findings:
                raise ValueError("independent return audit: "+str(findings))
            fixed = {o.identity:o.position for o in cell.request.observations}
            cb, = (a for a in fixed if a.component in cell.request.targets and a.name == "CB")
            cb_record, = (o for o in cell.request.observations if o.identity == cb)
            if state["cb"] != json.loads(json.dumps(asdict(cb_record))):
                raise ValueError("invalid CB record")
            for values in phases.values():
                merged = fixed | {o.identity:o.position for o in values}
                if any(merged[a] != p for a,p in fixed.items()) or merged[cb] != fixed[cb]:
                    raise ValueError("observed coordinates changed: "+case)
            old_path = old/(case+"-starts")
            old_pool = json.loads(pinned(old_path/"complete.json",prior[case]["pool_sha256"]))["members"]
            winner = prior[case]["choices"]["frozen"]
            prior_atoms = observations(json.loads(pinned(old_path/winner,old_pool[winner]))["rounded"])
            phases["whole_on_same_atoms"] = tuple(o for o in prior_atoms if o.identity != cb)
            ref = {o.identity:o.position for o in extract_reference(cell)}
            for phase,atoms in phases.items():
                if {o.identity for o in atoms} != ref.keys() or len(atoms) != len(mask):
                    raise ValueError("holdout mask mismatch: "+case)
                rmsd = math.sqrt(math.fsum(math.dist(o.position,ref[o.identity])**2 for o in atoms)/len(atoms))
                if not math.isclose(rmsd,scores[case][phase],abs_tol=1e-12,rel_tol=0):
                    raise ValueError("RMSD mismatch: "+case)
            scored.add(case)
    if decisions.keys() != enrolled or scores.keys() != scored:
        raise ValueError("coverage mismatch")
    print(f"Verified {len(scored)}/{len(enrolled)} selections and paired measurements.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("pin")
    verify(**vars(parser.parse_args()))
