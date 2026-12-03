"""Primary-only prospective transfer of the frozen local χ1 agreement rule."""
from __future__ import annotations

import argparse
import json
import re
import traceback
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_comparison import git, sha
from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT
from scripts.chemical_reconstruction_aromatic_inputs import MASKS,pinned
from scripts.chemical_reconstruction_cycle_runner import prepare_cell
from scripts.chemical_reconstruction_local_chi1 import build_local
from scripts.chemical_reconstruction_role_agreement import ZERO, compare,score_arms
from scripts.chemical_reconstruction_tyr_transfer import start_pool

from dvbfixer.chemical_reconstruction.cycle_contract import compile_cycle_problem
from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.cycle_s1_admission import compile_s1_admission
from dvbfixer.chemical_reconstruction.cycle_source import bind_cycle_source
from dvbfixer.chemical_reconstruction.cycle_source_intrinsic import PlacementSource,read_source_intrinsic,run_source_intrinsic
from dvbfixer.chemical_reconstruction.cycle_topology_plan import compile_cycle_topology_plan

PIN = "9760d24d8bd0a1d1190d1b8ac422179f590032b9db43139283162ead254ceacd"
MIDPOINT_PIN = "0fa58d264aed62e1013c86012cbc0bd50476d12a1ffccaa88ef1f5753074ae79"


def run(output,midpoint=False):
    if git("status","--porcelain"):
        raise ValueError("dirty research revision")
    folder,pin = ("physical-primary-sources-05",MIDPOINT_PIN) if midpoint else ("physical-primary-sources-04",PIN)
    ledger = json.loads(pinned(ROOT/folder/"final.json",pin))
    evidence = OwnedRun(output)
    evidence.write("snapshot.json",dict(ledger=ledger,ledger_sha256=pin,commit=git("rev-parse","HEAD")))
    states,ready = {},{}
    for case,entry in ledger.items():
        if not entry.get("admitted"):
            states[case] = dict(excluded=entry["error"])
            continue
        state = states[case] = {}
        try:
            site = entry["site"]
            residue, = site["targets"]
            cell = prepare_cell(site,dict(parent=residue,state=residue),MASKS[residue].split("-"),None)
            problem = compile_cycle_problem(cell.request,cell.anchors)
            topology = compile_cycle_topology_plan(problem)
            source = PlacementSource(problem,cell.prepared,bind_cycle_source(problem,cell.prepared),topology,
                                     compile_s1_admission(problem,topology))
            intrinsic,base,path = (output/(case+"-"+suffix) for suffix in ("intrinsic","base","local"))
            run_source_intrinsic(source,intrinsic)
            state["intrinsic_pin"] = sha((intrinsic/"manifest.json").read_bytes())
            decision,manifest = start_pool(source,read_source_intrinsic(source,intrinsic),"geometric",case,
                                           base,residue,(0,30,-30,60,-60,90))
            label = decision["ranking"]["ranked"]
            state.update(primary=label,base_pin=sha((base/"complete.json").read_bytes()))
            if label is None:
                continue
            row = json.loads(pinned(base/label,manifest["members"][label]))
            local = state["search"] = build_local(cell,residue,case,label,row,intrinsic,path)
            if midpoint:
                match = re.fullmatch(r"chi1-([+-]\d+)\.json",local["selected"])
                if not match:
                    raise ValueError("unrecognized displacement")
                step = int(match[1])/2
                midpath = output/(case+"-midpoint")
                mid = state["midpoint"] = build_local(cell,residue,case,label,row,intrinsic,midpath,
                                                      offsets=(0,step) if step else (0,))
                def read_member(folder,search,name):
                    members = json.loads(pinned(folder/"complete.json",search["pool_sha256"]))["members"]
                    return json.loads(pinned(folder/name,members[name]))
                choices = state["choices"] = dict(original=ZERO,local=local["selected"])
                rows = {n:read_member(path,local,n) for n in set(choices.values())}
                name = f"chi1-{step:+g}.json"
                if name in mid["eligible"]:
                    choices["midpoint"] = name
                    rows[name] = read_member(midpath,mid,name)
            else:
                state["choices"],rows = compare(cell,path,local)
            ready[case] = cell,residue,rows
        except Exception:
            state["error"] = traceback.format_exc()
    evidence.write("decisions.json",states)
    scores = {k:score_arms(cell,r,rows,states[k]["choices"]) for k,(cell,r,rows) in ready.items()}
    evidence.write("scores.json",scores)
    evidence.write("complete.json",dict(members=dict(evidence.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--midpoint",action="store_true",help="Run the independent fixed half-step series")
    run(**vars(parser.parse_args()))
