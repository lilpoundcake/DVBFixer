"""Paired axial scaling vs planar least squares on the frozen transfer sites."""
from __future__ import annotations

import argparse
import json
import traceback
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_comparison import git, sha
from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS, pinned
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_fixed_edge import build

from dvbfixer.chemical_reconstruction.cycle_contract import compile_cycle_problem
from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.cycle_s1_admission import compile_s1_admission
from dvbfixer.chemical_reconstruction.cycle_source import bind_cycle_source
from dvbfixer.chemical_reconstruction.cycle_source_intrinsic import PlacementSource, run_source_intrinsic
from dvbfixer.chemical_reconstruction.cycle_topology_plan import compile_cycle_topology_plan
from dvbfixer.chemical_reconstruction.heldout_scoring import measure_heavy_holdout

PIN = "ff18e92bbd094070dca95f294a623d02d9c421d8e2e09ca1e529143bdb3cd423"


def run(output, anchor_pattern="edge"):
    if git("status","--porcelain"):
        raise ValueError("transfer requires clean revision")
    ledger = json.loads(pinned(ROOT/"edge-transfer-preflight-01/preflight.json",PIN))
    run = OwnedRun(output)
    run.write("snapshot.json",dict(commit=git("rev-parse","HEAD"),ledger=ledger,ledger_sha256=PIN,
                                   anchor_pattern=anchor_pattern))
    decisions, ready = {}, {}
    for case,entry in ledger.items():
        if not entry.get("admitted"):
            decisions[case] = dict(excluded=entry["error"])
            continue
        site = entry["site"]
        residue, = site["targets"]
        second = {"edge":"CD1","chord":"CE2","distal":"CH2" if residue=="TRP" else "CZ"}[anchor_pattern]
        try:
            parent = prepare_cell(site,dict(parent=residue,state=residue),MASKS[residue].split("-")[1:],None)
            problem = compile_cycle_problem(parent.request,parent.anchors)
            topology = compile_cycle_topology_plan(problem)
            source = PlacementSource(problem,parent.prepared,bind_cycle_source(problem,parent.prepared),
                                     topology,compile_s1_admission(problem,topology))
            directory = output/(case+"-intrinsic")
            run_source_intrinsic(source,directory)
            state = decisions[case] = dict(intrinsic_sha256=sha((directory/"manifest.json").read_bytes()))
        except Exception:
            decisions[case] = dict(error=traceback.format_exc())
            continue
        for arm in ("axial","fit"):
            path = output/(case+"-"+arm)
            try:
                cell,state[arm] = build(case,site,None,parent.request.digest,path,intrinsic_root=output,
                                        axial_scale=arm=="axial", second=second)
                if state[arm]["selected"]:
                    ready[case,arm] = cell,path,state[arm]
            except Exception:
                state[arm] = dict(error=traceback.format_exc())
    run.write("decisions.json",decisions)
    scores = {}
    for (case,arm),(cell,path,state) in ready.items():
        members = json.loads(pinned(path/"complete.json",state["pool_sha256"]))["members"]
        name = state["selected"]
        row = json.loads(pinned(path/name,members[name]))
        scores.setdefault(case,{})[arm] = measure_heavy_holdout(
            cell.request,observations(row["rounded"]),extract_reference(cell))[1]
    run.write("scores.json",scores)
    run.write("complete.json",dict(members=dict(run.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--anchor-pattern",choices=("edge","chord","distal"),default="edge")
    run(**vars(parser.parse_args()))
