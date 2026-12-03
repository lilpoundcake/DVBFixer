"""Rebuild one fixed half-step per previously selected primary displacement."""
import argparse
import re
import traceback
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_comparison import git
from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT
from scripts.chemical_reconstruction_aromatic_inputs import MASKS,pinned
from scripts.chemical_reconstruction_chi1_offset import PRIMARY
from scripts.chemical_reconstruction_cycle_runner import prepare_cell
from scripts.chemical_reconstruction_distal_planes import load
from scripts.chemical_reconstruction_local_chi1 import build_local
from scripts.chemical_reconstruction_pose_alternatives import HISTORICAL_POOL
from scripts.chemical_reconstruction_role_agreement import COHORTS,score_arms

from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun


def run(output):
    if git("status","--porcelain"):
        raise ValueError("dirty research revision")
    evidence = OwnedRun(output)
    evidence.write("snapshot.json",dict(commit=git("rev-parse","HEAD"),primary=PRIMARY,roles=COHORTS))
    states,ready = {},{}
    for group,(folder,pin,parent) in dict(COHORTS,primary=(*PRIMARY,None)).items():
        path = ROOT/folder
        snapshot = load(path,pin,"snapshot.json")
        previous = load(path,pin,"decisions.json")
        if parent:
            snapshot_pin = snapshot["source"]
            snapshot = load(ROOT/parent,snapshot_pin,"snapshot.json")
            starts = load(ROOT/parent,snapshot_pin,"decisions.json")
            base = HISTORICAL_POOL if snapshot.get("historical_pool") else ROOT/parent
        else:
            base = path
            starts = previous
        for case,entry in snapshot["ledger"].items():
            key = group+"/"+case
            if not entry.get("admitted"):
                states[key] = dict(excluded=entry["error"])
                continue
            state = states[key] = {}
            try:
                site = entry["site"]
                residue, = site["targets"]
                cell = prepare_cell(site,dict(parent=residue,state=residue),MASKS[residue].split("-"),None)
                start = starts[case]
                local = previous[case]["primary" if parent else "search"]
                label = local["previous"]
                original = load(base/(case if parent else case+"-base"),start["pool_sha256" if parent else "base_pin"],label)
                full = load(path/(case+("-primary" if parent else "-local")),local["pool_sha256"],local["selected"])
                match = re.fullmatch(r"chi1-([+-]\d+)\.json",local["selected"])
                if not match:
                    raise ValueError("unrecognized displacement")
                step = int(match[1])/2
                directory = output/(group+"-"+case)
                intrinsic = base/(case+"-intrinsic")
                pinned(intrinsic/"manifest.json",start["intrinsic_sha256" if parent else "intrinsic_pin"])
                built = build_local(cell,residue,case,label,original,intrinsic,directory,
                                    offsets=(0,step) if step else (0,))
                name = f"chi1-{step:+g}.json"
                state.update(step=step,pool=built["pool_sha256"],accepted=name in built["eligible"])
                if state["accepted"]:
                    mid = load(directory,state["pool"],name)
                    ready[key] = cell,residue,dict(original=original,local=full,midpoint=mid)
            except Exception:
                state["error"] = traceback.format_exc()
    evidence.write("decisions.json",states)
    scores = {}
    for key,(cell,residue,rows) in ready.items():
        values = score_arms(cell,residue,rows,dict(original="original",local="local",guarded="midpoint"))
        scores[key] = dict(original=values["original"],local=values["local"],midpoint=values["guarded"])
    evidence.write("scores.json",scores)
    evidence.write("complete.json",dict(members=dict(evidence.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    run(parser.parse_args().output)
