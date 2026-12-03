"""Masked single-angle control on previously scored second-occurrence TRPs."""
import argparse
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS,pinned
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_distal_planes import load
from scripts.chemical_reconstruction_indole_template import PANELS
from scripts.chemical_reconstruction_local_chi1 import build_local
from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.heldout_scoring import measure_heavy_holdout


def run(output):
    folder = "indole-joint-02"
    parent, pin = ROOT/folder, PANELS[folder]
    evidence = OwnedRun(output)
    evidence.write("source.json",dict(pin=pin,angle_degrees=115.6))
    ledger = load(parent,pin,"snapshot.json")["ledger"]
    states, ready = {}, {}
    for case, state in load(parent,pin,"decisions.json").items():
        if "excluded" in state:
            states[case] = dict(excluded=state["excluded"])
            continue
        site = ledger[case]["site"]
        cell = prepare_cell(site,dict(parent="TRP",state="TRP"),MASKS["TRP"].split("-"),None)
        original = load(parent/(case+"-base"),state["base_pin"],state["original"])
        intrinsic = parent/(case+"-intrinsic")
        pinned(intrinsic/"manifest.json",state["intrinsic_pin"])
        choice = build_local(cell,"TRP",case,state["original"],original,intrinsic,output/case,
                             offsets=(0,),trp_bend=115.6)
        states[case] = choice
        ready[case] = cell, original, choice
    evidence.write("decisions.json",states)
    scores = {}
    for case,(cell,original,choice) in ready.items():
        ref = extract_reference(cell)
        def score(row):
            return measure_heavy_holdout(cell.request,observations(row["rounded"]),ref)[1]
        scores[case] = dict(original=score(original))
        if choice["selected"] is not None:
            row = load(output/case,choice["pool_sha256"],choice["selected"])
            scores[case]["bend"] = score(row)
    evidence.write("scores.json",scores)
    evidence.write("complete.json",dict(members=dict(evidence.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    run(parser.parse_args().output)
