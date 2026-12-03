"""Read-only diagnostic of ambiguity in the original single-pose pools."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_comparison import git
from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS,pinned
from scripts.chemical_reconstruction_aromatic_ranking import rank_accepted
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_distal_planes import load
from scripts.chemical_reconstruction_local_chi1 import COHORTS, CONTROL

from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.heldout_scoring import measure_heavy_holdout


def run(output,control):
    if git("status","--porcelain"):
        raise ValueError("shortlist readback requires frozen revision")
    evidence = OwnedRun(output)
    cohorts = CONTROL if control else COHORTS
    evidence.write("snapshot.json",dict(cohorts=cohorts,commit=git("rev-parse","HEAD")))
    decisions,ready = {},{}
    for folder,pin in cohorts.items():
        base = ROOT/folder
        snapshot,old = (load(base,pin,n) for n in ("snapshot.json","decisions.json"))
        sites = {k:e["site"] for k,e in snapshot["ledger"].items() if e.get("admitted")} if control else snapshot["sites"]
        for case,site in sites.items():
            residue, = site["targets"]
            cell = prepare_cell(site,dict(parent=residue,state=residue),MASKS[residue].split("-"),None)
            path = base/(case if control else case+"-starts")
            pool = json.loads(pinned(path/"complete.json",old[case]["pool_sha256"]))["members"]
            rows = {n:json.loads(pinned(path/n,h)) for n,h in pool.items()}
            ranked = rank_accepted(cell.request,rows.items())
            expected = old[case]["selected"] if control else old[case]["choices"]["frozen"]
            if expected != ranked["ranked"]:
                raise ValueError("frozen decision drift")
            cand = ranked["candidates"]
            order = sorted(cand,key=lambda n:(cand[n]["total"],cand[n]["objective"],cand[n]["movement"],n))
            reps = {}
            for n in order:
                chi = cand[n]["chi1"]
                label = min((-60,60,180,0),key=lambda a:abs(math.remainder(chi-a,360)))
                if abs(math.remainder(chi-label,360))>1e-8:
                    raise ValueError("unexpected parent chi1")
                reps.setdefault(label,n)
            decisions[case] = dict(single=order[:1],top3=order[:3],families=list(reps.values())[:3])
            ready[case] = cell,path,pool
    evidence.write("decisions.json",decisions)
    results = {}
    for case,(cell,path,pool) in ready.items():
        ref = extract_reference(cell)
        values = {n:measure_heavy_holdout(cell.request,observations(json.loads(pinned(path/n,pool[n]))["rounded"]),ref)[1]
                  for n in set().union(*decisions[case].values())}
        results[case] = {arm:min(values[n] for n in names) for arm,names in decisions[case].items() if names}
    evidence.write("scores.json",results)
    evidence.write("complete.json",dict(members=dict(evidence.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--control",action="store_true")
    run(**vars(parser.parse_args()))
