"""Compare sparse and expanded plane sampling without changing the distal mask."""
from __future__ import annotations

import argparse
import json
import traceback
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_comparison import git
from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS, pinned
from scripts.chemical_reconstruction_aromatic_ranking import rank_accepted
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_fixed_cg import BASE, COHORTS, PIN
from scripts.chemical_reconstruction_fixed_edge import build

from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.heldout_scoring import measure_heavy_holdout

DISTAL = ROOT/"ring-distal-01"
DISTAL_PIN = "651704ab927977d8e7d3458158c28dd722ff712c035700044ead8af9fe6334d6"


def load(path,pin,name):
    members = json.loads(pinned(path/"complete.json",pin))["members"]
    return json.loads(pinned(path/name,members[name]))


def run(output,control):
    if git("status","--porcelain"):
        raise ValueError("plane comparison requires frozen revision")
    evidence = OwnedRun(output)
    if control:
        ledger = load(DISTAL,DISTAL_PIN,"snapshot.json")["ledger"]
        sites = {k:e["site"] for k,e in ledger.items() if e.get("admitted")}
        old = load(DISTAL,DISTAL_PIN,"decisions.json")
        base = DISTAL
    else:
        sites = {}
        for cohort,pin in COHORTS.items():
            sites.update(load(ROOT/cohort,pin,"snapshot.json")["sites"])
        old = load(BASE,PIN,"decisions.json")
        base = BASE
    evidence.write("snapshot.json",dict(commit=git("rev-parse","HEAD"),control=control,sites=sites,
                                         distal_pin=DISTAL_PIN,cb_pin=PIN,cohorts=COHORTS))
    states,ready = {},{}
    for case,site in sites.items():
        try:
            residue, = site["targets"]
            if control:
                parent = prepare_cell(site,dict(parent=residue,state=residue),MASKS[residue].split("-")[1:],None)
                digest = parent.request.digest
                pinned(base/(case+"-intrinsic")/"manifest.json",old[case]["intrinsic_sha256"])
            else:
                digest = old[case]["request"]
            path = output/case
            tip = "CH2" if residue=="TRP" else "CZ"
            cell,state = build(case,site,None,digest,path,intrinsic_root=base,axial_scale=True,
                               second=tip,plane_offsets=(0,30,60,90,120,150))
            members = json.loads(pinned(path/"complete.json",state["pool_sha256"]))["members"]
            originals = {n:h for n,h in members.items() if "-rot" not in n}
            if control:
                previous = old[case]["axial"]
                old_members = json.loads(pinned(DISTAL/(case+"-axial")/"complete.json",previous["pool_sha256"]))["members"]
                if originals != old_members:
                    raise ValueError("original label digest mismatch")
            rows = {n:json.loads(pinned(path/n,h)) for n,h in members.items()}
            sparse = rank_accepted(cell.request,[(n,rows[n]) for n in originals])
            if control and sparse["ranked"] != old[case]["axial"]["selected"]:
                raise ValueError("prior selection mismatch")
            state.update(sparse=sparse["ranked"],sparse_eligible=len(sparse["candidates"]))
            states[case] = state
            if state["selected"]:
                ready[case] = cell,path,members
        except Exception:
            states[case] = dict(error=traceback.format_exc())
    evidence.write("decisions.json",states)
    scores = {}
    for case,(cell,path,members) in ready.items():
        reference = extract_reference(cell)
        values = {}
        for n,h in members.items():
            row = json.loads(pinned(path/n,h))
            if row["status"]=="accepted":
                values[n] = measure_heavy_holdout(cell.request,observations(row["rounded"]),reference)[1]
        picked = states[case]
        scores[case] = {arm:values[picked[arm]] for arm in ("sparse","selected") if picked[arm]}
        scores[case]["best_expanded"] = min(values.values())
        original = [v for n,v in values.items() if "-rot" not in n]
        if original:
            scores[case]["best_sparse"] = min(original)
    evidence.write("scores.json",scores)
    evidence.write("complete.json",dict(members=dict(evidence.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--control",action="store_true")
    run(**vars(parser.parse_args()))
