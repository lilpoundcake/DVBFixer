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
from scripts.chemical_reconstruction_aromatic_ranking import rank_accepted
from scripts.chemical_reconstruction_distal_planes import load
from scripts.chemical_reconstruction_tyr_transfer import start_pool

from dvbfixer.chemical_reconstruction.cycle_contract import compile_cycle_problem
from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.cycle_s1_admission import compile_s1_admission
from dvbfixer.chemical_reconstruction.cycle_source import bind_cycle_source
from dvbfixer.chemical_reconstruction.cycle_source_intrinsic import PlacementSource, read_source_intrinsic, run_source_intrinsic
from dvbfixer.chemical_reconstruction.cycle_topology_plan import compile_cycle_topology_plan
from dvbfixer.chemical_reconstruction.heldout_scoring import measure_heavy_holdout

PIN = "06134fc5ea252134a5c2c57d5442bec671e3806233c71cc037c5f346c343eeff"
PHYSICAL_PIN = "e03aaf3d74addf501521a65e78dd63d9dfd0238bc0922221e2f31ee1644e17bb"
CATALOG_SOURCE = ("physical-alternatives-sources-03", "67d42da5410fff048cfe1d30350c79cd27f10a61e968cb5fb89a6a1a2183cca4")
HISTORICAL_POOL = ROOT/"pose-alternatives-01"
HISTORICAL_PIN = "2317f7a9a5dd09aae7cf8842b766350a9fed0b1196825717c920c249ee89bcc0"


def choose(ranking, residue):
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
    # duplicate intrinsic branches. None replays historical named-flip lists.
    period = 6 if residue in {"PHE", "TYR"} else 12
    def bins(n):
        row = candidates[n]
        return round(row["chi1"]/30)%12, round(row["chi2"]/30)%period
    first,second = bins(primary)
    roles = {"primary":primary}
    for n in order[1:]:
        chi1,chi2 = bins(n)
        if chi1==first and chi2!=second:
            roles.setdefault("alternative_chi2",n)
        elif chi1!=first:
            roles.setdefault("alternative_chi1",n)
    return roles,order[:3]


def run(output, historical=False, catalog=False):
    if git("status","--porcelain"):
        raise ValueError("prospective experiment requires clean revision")
    folder,pin = ("pose-alternatives-sources-01",PIN) if historical else ("physical-alternatives-sources-01",PHYSICAL_PIN)
    if catalog:
        folder,pin = CATALOG_SOURCE
    ledger = json.loads(pinned(ROOT/folder/"final.json",pin))
    previous = load(HISTORICAL_POOL,HISTORICAL_PIN,"decisions.json") if historical else {}
    evidence = OwnedRun(output)
    evidence.write("snapshot.json",dict(commit=git("rev-parse","HEAD"),ledger=ledger,ledger_sha256=pin,
                                        pose_policy="physical-ring-plane",historical_pool=HISTORICAL_PIN if historical else None))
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
            base = HISTORICAL_POOL if historical else output
            parent,path = base/(case+"-intrinsic"),base/case
            if historical:
                pinned(parent/"manifest.json",previous[case]["intrinsic_sha256"])
                manifest = json.loads(pinned(path/"complete.json",previous[case]["pool_sha256"]))
                ranking = rank_accepted(cell.request,((n,json.loads(pinned(path/n,h))) for n,h in manifest["members"].items()))
                if ranking["ranked"] != previous[case]["roles"]["primary"]:
                    raise ValueError("historical primary changed")
            else:
                run_source_intrinsic(source,parent)
                decision,manifest = start_pool(source,read_source_intrinsic(source,parent),"geometric",case,path,
                                               residue,(0,30,-30,60,-60,90))
                ranking = decision["ranking"]
            roles,top3 = choose(ranking,residue)
            payload = {}
            for role,n in roles.items():
                digest = manifest["members"][n]
                row = json.loads(pinned(path/n,digest))
                if row["status"]!="accepted" or row["findings"]:
                    raise ValueError("noneligible alternative")
                payload[role] = dict(label=n,member_sha256=digest,rounded=row["rounded"])
            names = [["CD1","CD2"],["CE1","CE2"]] if residue in {"PHE","TYR"} else []
            evidence.write(case+"-poses.json",dict(request=cell.request.digest,poses=payload,
                                                   coupled_equivalent_name_pairs=names))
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
    series = parser.add_mutually_exclusive_group()
    series.add_argument("--historical",action="store_true",help="Reclassify the sealed eight-site pool")
    series.add_argument("--catalog",action="store_true",help="Use the frozen second-occurrence catalog")
    run(**vars(parser.parse_args()))
