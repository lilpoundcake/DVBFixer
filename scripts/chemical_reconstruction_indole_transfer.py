"""Transfer the sealed opposed-indole joint search to second-occurrence sites."""
import argparse
import json
import traceback
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_comparison import git,sha
from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT,observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS,pinned
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_distal_planes import load
from scripts.chemical_reconstruction_indole_joint import joint_search
from scripts.chemical_reconstruction_local_chi1 import build_local
from scripts.chemical_reconstruction_tyr_transfer import start_pool

from dvbfixer.chemical_reconstruction.cycle_contract import compile_cycle_problem
from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.cycle_s1_admission import compile_s1_admission
from dvbfixer.chemical_reconstruction.cycle_source import bind_cycle_source
from dvbfixer.chemical_reconstruction.cycle_source_intrinsic import PlacementSource,read_source_intrinsic,run_source_intrinsic
from dvbfixer.chemical_reconstruction.cycle_topology_plan import compile_cycle_topology_plan
from dvbfixer.chemical_reconstruction.heldout_scoring import measure_heavy_holdout

PIN = "c36f93d701b0b926b80184bab096c52d04d2189fa65eeed6b6968699b41d7c77"
BEND_LEDGER = "0422c08a45cc1a9cd1b11a996a376af02619cc20e3cafd917d06292feeade99b"


def run(output, bend=False):
    if git("status","--porcelain"):
        raise ValueError("dirty research revision")
    path,pin = (("indole-bend-sources-03/ledger.json", BEND_LEDGER) if bend else
                ("indole-joint-sources-02/final.json", PIN))
    ledger = json.loads(pinned(ROOT/path,pin))
    evidence = OwnedRun(output)
    evidence.write("snapshot.json",dict(commit=git("rev-parse","HEAD"),ledger=ledger,ledger_sha256=pin))
    states,ready = {},{}
    for case,entry in ledger.items():
        if not entry.get("admitted"):
            states[case] = dict(excluded=entry["error"])
            continue
        state = states[case] = {}
        try:
            cell = prepare_cell(entry["site"],dict(parent="TRP",state="TRP"),MASKS["TRP"].split("-"),None)
            problem = compile_cycle_problem(cell.request,cell.anchors)
            topology = compile_cycle_topology_plan(problem)
            source = PlacementSource(problem,cell.prepared,bind_cycle_source(problem,cell.prepared),topology,
                                     compile_s1_admission(problem,topology))
            intrinsic,base = output/(case+"-intrinsic"),output/(case+"-base")
            run_source_intrinsic(source,intrinsic)
            state["intrinsic_pin"] = sha((intrinsic/"manifest.json").read_bytes())
            decision,manifest = start_pool(source,read_source_intrinsic(source,intrinsic),"geometric",case,
                                           base,"TRP",(0,30,-30,60,-60,90))
            state["base_pin"] = sha((base/"complete.json").read_bytes())
            ranking = decision["ranking"]
            original = state["original"] = ranking["ranked"]
            if original is None:
                continue
            coarse = {n:json.loads(pinned(base/n,manifest["members"][n])) for n in ranking["candidates"]}
            if bend:
                dest = output/(case+"-bend")
                choice = build_local(cell,"TRP",case,original,coarse[original],intrinsic,dest,
                                     offsets=(0,),trp_bend=115.6)
                state["bend"] = choice
                alternatives = {n:load(dest,choice["pool_sha256"],n) for n in choice["eligible"]}
                ready[case] = cell,{original:coarse[original]},alternatives
                continue
            joint = joint_search(cell,case,case,intrinsic,output,coarse,ranking,original,state)
            ready[case] = cell,coarse,joint
        except Exception:
            state["error"] = traceback.format_exc()
    evidence.write("decisions.json",states)
    scores = {}
    for case,(cell,coarse,joint) in ready.items():
        ref = extract_reference(cell)
        def values(rows):
            return {n:measure_heavy_holdout(cell.request,observations(row["rounded"]),ref)[1] for n,row in rows.items()}
        base,local = values(coarse),values(joint)
        state = states[case]
        if bend:
            scores[case] = dict(original=base[state["original"]])
            if state["bend"]["selected"] is not None:
                scores[case]["bend"] = local[state["bend"]["selected"]]
            continue
        scores[case] = dict(original=base[state["original"]],selected=local[state["selected"]],
                            coarse_best=min(base.values()),joint_best=min(local.values()))
    evidence.write("scores.json",scores)
    evidence.write("complete.json",dict(members=dict(evidence.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--bend",action="store_true")
    run(**vars(parser.parse_args()))
