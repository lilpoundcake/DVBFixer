"""Retrospective fixed-family TRP ring ranking without changing source poses."""
import argparse
import json
import subprocess
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_comparison import git,sha
from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT,observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS,pinned
from scripts.chemical_reconstruction_aromatic_ranking import rank_accepted
from scripts.chemical_reconstruction_chi1_offset import PRIMARY
from scripts.chemical_reconstruction_cycle_runner import prepare_cell,extract_reference
from scripts.chemical_reconstruction_distal_planes import load
from scripts.chemical_reconstruction_pose_alternatives import HISTORICAL_POOL,HISTORICAL_PIN
from scripts.chemical_reconstruction_trp_chi1_test import backbone

from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.heldout_scoring import measure_heavy_holdout

COHORTS = (
    (HISTORICAL_POOL,HISTORICAL_PIN,False),
    (ROOT/"physical-alternatives-03","1f1e4591ab310153beac1a9219ff92dea00501679435fcda5cf7ca499f6601e2",False),
    (ROOT/PRIMARY[0],PRIMARY[1],True),
    (ROOT/"physical-primary-05","1075e7479e71b89a8e2f5516a36c8936c51116cc8663f35ba7defa944e19ff16",True),
)


def run(output,interpreter):
    if git("status","--porcelain"):
        raise ValueError("dirty research revision")
    evidence = OwnedRun(output)
    evidence.write("snapshot.json",dict(commit=git("rev-parse","HEAD"),sources={p.name:h for p,h,_ in COHORTS}))
    ready,inputs,omitted = {},{},{}
    for path,pin,primary_only in COHORTS:
        ledger = load(path,pin,"snapshot.json")["ledger"]
        states = load(path,pin,"decisions.json")
        for case,entry in ledger.items():
            if not case.endswith("-TRP"):
                continue
            key = path.name+"/"+case
            if not entry.get("admitted"):
                omitted[key] = entry["error"]
                continue
            cell = prepare_cell(entry["site"],dict(parent="TRP",state="TRP"),MASKS["TRP"].split("-"),None)
            st = states[case]
            original = st["primary"] if primary_only else st["roles"]["primary"]
            directory = path/(case+"-base" if primary_only else case)
            pool_pin = st["base_pin" if primary_only else "pool_sha256"]
            files = json.loads(pinned(directory/"complete.json",pool_pin))["members"]
            rows = {n:json.loads(pinned(directory/n,h)) for n,h in files.items()}
            ranked = rank_accepted(cell.request,rows.items())
            if ranked["ranked"]!=original:
                raise ValueError("original primary mismatch")
            c = ranked["candidates"]
            def grid(angle):
                result = round(angle/30)*30
                if abs(angle-result)>1e-8:
                    raise ValueError("unexpected off-grid dihedral")
                return result%360
            chi1 = grid(c[original]["chi1"])
            angles = {n:grid(v["chi2"]) for n,v in c.items() if grid(v["chi1"])==chi1}
            inputs[key] = dict(backbone=backbone(cell.request),chi1=chi1,chi2=angles)
            ready[key] = cell,original,rows,c
    evidence.write("omitted.json",omitted)
    evidence.write("queries.json",inputs)
    result = output/"ordinal.json"
    subprocess.run([str(interpreter),"-m","scripts.chemical_reconstruction_trp_chi2_query",
                    str(output/"queries.json"),str(result)],check=True)
    evidence.members[result.name] = sha(result.read_bytes())
    answer = json.loads(pinned(result,evidence.members[result.name]))
    if answer["input_sha256"]!=evidence.members["queries.json"] or answer["order"].keys()!=inputs.keys():
        raise ValueError("unbound query")
    decisions = {}
    for key,order in answer["order"].items():
        _,original,rows,c = ready[key]
        if order.keys()!=inputs[key]["chi2"].keys():
            raise ValueError("candidate labels mismatch")
        chosen = min(order,key=lambda n:(order[n],c[n]["total"],rows[n]["objective"],rows[n]["movement"],n))
        decisions[key] = dict(original=original,prior=chosen)
    evidence.write("decisions.json",decisions)
    scores = {}
    for key,choices in decisions.items():
        cell,_,rows,_ = ready[key]
        ref = extract_reference(cell)
        values = {n:measure_heavy_holdout(cell.request,observations(rows[n]["rounded"]),ref)[1]
                  for n in inputs[key]["chi2"]}
        scores[key] = {arm:values[n] for arm,n in choices.items()} | dict(best_same_chi1=min(values.values()))
    evidence.write("scores.json",scores)
    evidence.write("complete.json",dict(members=dict(evidence.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("interpreter",type=Path)
    run(**vars(parser.parse_args()))
