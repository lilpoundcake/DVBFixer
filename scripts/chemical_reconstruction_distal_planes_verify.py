"""Recheck sparse/expanded choices and RMSDs without building poses."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_diagnosis import observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS, pinned
from scripts.chemical_reconstruction_aromatic_ranking import rank_accepted
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_distal_planes import load

from dvbfixer.chemical_reconstruction.cycle_audit import measure_cycle_geometry, round_cycle_additions
from dvbfixer.chemical_reconstruction.cycle_contract import compile_cycle_problem
from dvbfixer.chemical_reconstruction.cycle_source import bind_cycle_source


def verify(output,pin):
    sites = load(output,pin,"snapshot.json")["sites"]
    decisions = load(output,pin,"decisions.json")
    scores = load(output,pin,"scores.json")
    if sites.keys() != decisions.keys():
        raise ValueError("enrollment mismatch")
    checked, scored = 0,set()
    for case,site in sites.items():
        state = decisions[case]
        if "error" in state:
            continue
        path = output/case
        members = json.loads(pinned(path/"complete.json",state["pool_sha256"]))["members"]
        rows = {n:json.loads(pinned(path/n,h)) for n,h in members.items()}
        residue, = site["targets"]
        tip = "CH2" if residue=="TRP" else "CZ"
        mask = [n for n in MASKS[residue].split("-") if n not in {"CB","CG",tip}]
        cell = prepare_cell(site,dict(parent=residue,state=residue),mask,None)
        problem = compile_cycle_problem(cell.request,cell.anchors)
        metadata = bind_cycle_source(problem,cell.prepared)
        reference = {o.identity:o.position for o in extract_reference(cell)}
        distances = {}
        for n,row in rows.items():
            if "raw" not in row:
                continue
            checked += 1
            raw,rounded = (observations(row[t]) for t in ("raw","rounded"))
            if round_cycle_additions(raw) != rounded or row["solver"] is not None:
                raise ValueError("rounding or placement method mismatch")
            for phase,atoms in (("raw",raw),("rounded",rounded)):
                if {o.identity for o in atoms} != reference.keys() or len(atoms) != len(reference):
                    raise ValueError("fixed observations or mask mismatch")
                audit = measure_cycle_geometry(problem,cell.prepared,metadata,atoms,phase=phase)
                if row["status"]=="accepted" and not audit.passed:
                    raise ValueError("failed geometry in accepted pool")
            if row["status"]=="accepted":
                distances[n] = math.sqrt(math.fsum(math.dist(o.position,reference[o.identity])**2 for o in rounded)/len(rounded))
        recovered = {}
        for key,best,count in (("selected","best_expanded","eligible"),("sparse","best_sparse","sparse_eligible")):
            labels = [n for n in rows if key=="selected" or "-rot" not in n]
            ranked = rank_accepted(cell.request,[(n,rows[n]) for n in labels])
            if ranked["ranked"] != state[key] or len(ranked["candidates"]) != state[count]:
                raise ValueError("frozen decision mismatch")
            if state[key]:
                recovered[key] = distances[state[key]]
                recovered[best] = min(distances[n] for n in ranked["candidates"])
        if recovered:
            scored.add(case)
            if scores[case].keys() != recovered.keys() or any(
                    abs(scores[case][k]-v)>1e-12 for k,v in recovered.items()):
                raise ValueError("score mismatch: "+case)
    if scored != scores.keys():
        raise ValueError("scored denominator mismatch")
    print(f"Verified {checked} candidate files; {len(scored)}/{len(sites)} sites scored")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("pin")
    verify(**vars(parser.parse_args()))
