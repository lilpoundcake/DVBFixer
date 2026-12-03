"""Private prospective one-primary/two-alternative aromatic pose bundles."""
from __future__ import annotations

import argparse
import json
import traceback
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_comparison import git, sha
from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS,pinned
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_tyr_transfer import start_pool

from dvbfixer.chemical_reconstruction.cycle_contract import compile_cycle_problem
from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.cycle_s1_admission import compile_s1_admission
from dvbfixer.chemical_reconstruction.cycle_source import bind_cycle_source
from dvbfixer.chemical_reconstruction.cycle_source_intrinsic import PlacementSource, read_source_intrinsic, run_source_intrinsic
from dvbfixer.chemical_reconstruction.cycle_topology_plan import compile_cycle_topology_plan
from dvbfixer.chemical_reconstruction.heldout_scoring import measure_heavy_holdout

PIN = "06134fc5ea252134a5c2c57d5442bec671e3806233c71cc037c5f346c343eeff"


def choose(ranking):
    candidates = ranking["candidates"]
    def key(n):
        r = candidates[n]
        return r["total"],r["objective"],r["movement"],n
    order = sorted(candidates,key=key)
    if not order:
        return {},[]
    primary = order[0]
    if primary != ranking["ranked"]:
        raise ValueError("primary differs from frozen selector")
    # The constructor samples discrete χ grids. Ignore numerical noise and
    # duplicate intrinsic branches; keep distinct named 180° ring flips.
    def bins(n):
        return tuple(round(candidates[n][k]/30)%12 for k in ("chi1","chi2"))
    first,second = bins(primary)
    roles = {"primary":primary}
    for n in order[1:]:
        chi1,chi2 = bins(n)
        if chi1==first and chi2!=second:
            roles.setdefault("alternative_chi2",n)
        elif chi1!=first:
            roles.setdefault("alternative_chi1",n)
    return roles,order[:3]


def run(output):
    if git("status","--porcelain"):
        raise ValueError("prospective experiment requires clean revision")
    ledger = json.loads(pinned(ROOT/"pose-alternatives-sources-01/final.json",PIN))
    evidence = OwnedRun(output)
    evidence.write("snapshot.json",dict(commit=git("rev-parse","HEAD"),ledger=ledger,ledger_sha256=PIN))
    states,ready = {},{}
    for case,entry in ledger.items():
        if not entry.get("admitted"):
            states[case] = dict(excluded=entry["error"])
            continue
        try:
            site = entry["site"]
            residue, = site["targets"]
            cell = prepare_cell(site,dict(parent=residue,state=residue),MASKS[residue].split("-"),None)
            problem = compile_cycle_problem(cell.request,cell.anchors)
            topology = compile_cycle_topology_plan(problem)
            source = PlacementSource(problem,cell.prepared,bind_cycle_source(problem,cell.prepared),
                                     topology,compile_s1_admission(problem,topology))
            parent,path = output/(case+"-intrinsic"),output/case
            run_source_intrinsic(source,parent)
            decision,manifest = start_pool(source,read_source_intrinsic(source,parent),"geometric",case,path,
                                           residue,(0,30,-30,60,-60,90))
            ranking = decision["ranking"]
            roles,top3 = choose(ranking)
            payload = {}
            for role,n in roles.items():
                digest = manifest["members"][n]
                row = json.loads(pinned(path/n,digest))
                if row["status"]!="accepted" or row["findings"]:
                    raise ValueError("noneligible alternative")
                payload[role] = dict(label=n,member_sha256=digest,rounded=row["rounded"])
            evidence.write(case+"-poses.json",dict(request=cell.request.digest,poses=payload))
            states[case] = dict(roles=roles,top3=top3,eligible=len(ranking["candidates"]),
                                pool_sha256=sha((path/"complete.json").read_bytes()),
                                intrinsic_sha256=sha((parent/"manifest.json").read_bytes()))
            if roles:
                ready[case] = cell,path,manifest["members"]
        except Exception:
            states[case] = dict(error=traceback.format_exc())
    evidence.write("decisions.json",states)
    results = {}
    for case,(cell,path,members) in ready.items():
        state = states[case]
        ref = extract_reference(cell)
        labels = set(state["roles"].values()) | set(state["top3"])
        rmsd = {n:measure_heavy_holdout(cell.request,observations(json.loads(pinned(path/n,members[n]))["rounded"]),ref)[1]
                for n in labels}
        roles = {role:rmsd[n] for role,n in state["roles"].items()}
        results[case] = dict(by_role=roles,best_returned=min(roles.values()),best_top3=min(rmsd[n] for n in state["top3"]))
    evidence.write("scores.json",results)
    evidence.write("complete.json",dict(members=dict(evidence.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    run(parser.parse_args().output)
