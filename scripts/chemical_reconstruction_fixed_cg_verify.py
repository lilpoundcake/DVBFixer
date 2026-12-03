"""Verify fixed-CG pool choices, source coordinates, geometry and distal RMSDs."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_comparison import sha
from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS, pinned
from scripts.chemical_reconstruction_aromatic_ranking import rank_accepted
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_fixed_cg import BASE, COHORTS, PIN

from dvbfixer.chemical_reconstruction.cycle_audit import measure_cycle_geometry, round_cycle_additions
from dvbfixer.chemical_reconstruction.cycle_contract import compile_cycle_problem
from dvbfixer.chemical_reconstruction.cycle_source import bind_cycle_source
from dvbfixer.chemical_reconstruction.template_comparison import masked_probe_source


def verify(output, pin):
    members = json.loads(pinned(output/"complete.json",pin))["members"]
    decisions = json.loads(pinned(output/"decisions.json",members["decisions.json"]))
    scores = json.loads(pinned(output/"scores.json",members["scores.json"]))
    prior_members = json.loads(pinned(BASE/"complete.json",PIN))["members"]
    prior = json.loads(pinned(BASE/"decisions.json",prior_members["decisions.json"]))
    enrolled, scored = set(), set()
    for cohort,cohort_pin in COHORTS.items():
        old = ROOT/cohort
        members = json.loads(pinned(old/"complete.json",cohort_pin))["members"]
        sites = json.loads(pinned(old/"snapshot.json",members["snapshot.json"]))["sites"]
        for case,site in sites.items():
            enrolled.add(case)
            state = decisions[case]
            if "error" in state:
                continue
            residue, = site["targets"]
            mask = MASKS[residue].split("-")[2:]
            cell = prepare_cell(site,dict(parent=residue,state=residue),mask,None)
            masked,_ = masked_probe_source(cell.prepared,cell.request)
            if cell.request.digest != state["request"] or sha(masked) != state["masked_sha256"]:
                raise ValueError("fixed source binding: "+case)
            fixed = {o.identity:o.position for o in cell.request.observations}
            cg, = observations([state["cg"]])
            if fixed[cg.identity] != cg.position:
                raise ValueError("incorrect observed CG: "+case)
            path = output/case
            pool = json.loads(pinned(path/"complete.json",state["pool_sha256"]))["members"]
            rows = {n:json.loads(pinned(path/n,h)) for n,h in pool.items()}
            ranked = rank_accepted(cell.request,rows.items())
            n = ranked["ranked"]
            if n != state["selected"] or len(ranked["candidates"]) != state["eligible"]:
                raise ValueError("frozen decision mismatch: "+case)
            if n is None:
                continue
            problem = compile_cycle_problem(cell.request,cell.anchors)
            metadata = bind_cycle_source(problem,cell.prepared)
            raw, rounded = (observations(rows[n][t]) for t in ("raw","rounded"))
            if round_cycle_additions(raw) != rounded:
                raise ValueError("rounded return mismatch: "+case)
            for phase,values in (("raw",raw),("rounded",rounded)):
                additions = {o.identity for o in values}
                if additions & fixed.keys() or additions != cell.request.ownership.generated:
                    raise ValueError("changed observation or incomplete return: "+case)
                if not measure_cycle_geometry(problem,cell.prepared,metadata,values,phase=phase).passed:
                    raise ValueError("geometry mismatch: "+case)
            parent = BASE/(case+"-starts")
            prev = prior[case]
            pool = json.loads(pinned(parent/"complete.json",prev["pool_sha256"]))["members"]
            label = prev["selected"]
            cb_values = observations(json.loads(pinned(parent/label,pool[label]))["rounded"])
            reference = {o.identity:o.position for o in extract_reference(cell)}
            for arm,values in (("fixed_cg",rounded),("fixed_cb",cb_values)):
                points = {o.identity:o.position for o in values if o.identity != cg.identity}
                if points.keys() != reference.keys():
                    raise ValueError("unmatched scoring masks: "+case)
                rmsd = math.sqrt(math.fsum(math.dist(p,reference[a])**2 for a,p in points.items())/len(points))
                if abs(scores[case][arm]-rmsd) > 1e-12:
                    raise ValueError("paired RMSD mismatch: "+case)
            scored.add(case)
    if decisions.keys() != enrolled or scores.keys() != scored:
        raise ValueError("coverage mismatch")
    print(f"Verified {len(scored)}/{len(enrolled)} scored sites")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("pin")
    verify(**vars(parser.parse_args()))
