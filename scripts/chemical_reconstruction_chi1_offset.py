"""Compare the two sealed primary predictions using a local within-well prior."""
import argparse
import json
import subprocess
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_comparison import git, sha
from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS,pinned
from scripts.chemical_reconstruction_cycle_runner import prepare_cell
from scripts.chemical_reconstruction_distal_planes import load
from scripts.chemical_reconstruction_role_agreement import COHORTS, ZERO, score_arms
from scripts.chemical_reconstruction_trp_chi1_test import backbone

from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.measurement import torsion_degrees

PRIMARY = ("physical-primary-04","3b8432074f107f789b746aad88fca11252a047e5af5e7fd57db2edcbaa1dbbe7")


def run(output,interpreter):
    if git("status","--porcelain"):
        raise ValueError("clean research revision required")
    evidence = OwnedRun(output)
    evidence.write("snapshot.json",dict(commit=git("rev-parse","HEAD"),primary=PRIMARY,roles=COHORTS))
    inputs,ready,omitted = {},{},{}
    for group,(folder,pin,parent) in dict(COHORTS,primary=(*PRIMARY,None)).items():
        path = ROOT/folder
        snapshot = load(path,pin,"snapshot.json")
        ledger = snapshot["ledger"] if parent is None else load(ROOT/parent,snapshot["source"],"snapshot.json")["ledger"]
        states = load(path,pin,"decisions.json")
        for case,entry in ledger.items():
            key = group+"/"+case
            if not entry.get("admitted"):
                omitted[key] = entry["error"]
                continue
            site = entry["site"]
            residue, = site["targets"]
            cell = prepare_cell(site,dict(parent=residue,state=residue),MASKS[residue].split("-"),None)
            state = states[case]["search" if parent is None else "primary"]
            directory = path/(case+("-local" if parent is None else "-primary"))
            labels = dict(original=ZERO,local=state["selected"])
            rows = {n:load(directory,state["pool_sha256"],n) for n in set(labels.values())}
            target, = cell.request.targets
            fixed = {o.identity.name:o.position for o in cell.request.observations if o.identity.component==target}
            angles = {}
            for arm,n in labels.items():
                points = fixed | {o.identity.name:o.position for o in observations(rows[n]["raw"])}
                angles[arm] = torsion_degrees(tuple(points[a] for a in ("N","CA","CB","CG")))
            inputs[key] = dict(backbone=backbone(cell.request,residue),residue=residue,**angles)
            ready[key] = cell,residue,rows,labels
    evidence.write("omitted.json",omitted)
    evidence.write("queries.json",inputs)
    result = output/"ordinal.json"
    subprocess.run([str(interpreter),"-m","scripts.chemical_reconstruction_chi1_offset_query",
                    str(output/"queries.json"),str(result)],check=True)
    evidence.members[result.name] = sha(result.read_bytes())
    answer = json.loads(pinned(result,evidence.members[result.name]))
    if answer["input_sha256"]!=evidence.members["queries.json"] or answer["choices"].keys()!=inputs.keys():
        raise ValueError("unbound query response")
    scores = {}
    for key,(cell,residue,rows,labels) in ready.items():
        scores[key] = score_arms(cell,residue,rows,dict(labels,guarded=labels[answer["choices"][key]]))
    evidence.write("scores.json",scores)
    evidence.write("complete.json",dict(members=dict(evidence.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("interpreter",type=Path)
    run(**vars(parser.parse_args()))
