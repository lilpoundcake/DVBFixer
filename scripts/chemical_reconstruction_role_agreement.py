"""Private contact-well veto on already sealed role-local χ1 proposals."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_comparison import git
from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS, pinned
from scripts.chemical_reconstruction_aromatic_union import secondary_phe_reference
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_distal_planes import load
from scripts.chemical_reconstruction_trp_packing import packing

from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.heldout_scoring import measure_heavy_holdout

COHORTS = {
    "catalog": ("physical-alternatives-local-03", "c64b2965a2feaefe1c576987ffded281d74495a3cabd85987b96ae81458093d2", "physical-alternatives-03"),
    "transfer": ("physical-alternatives-local-transfer-01", "daae637e21494cd00f7ca66eda0cecdbfe5d1e9d9356c877c4a44f018d8f5417", "physical-alternatives-replay-01"),
}
ZERO = "chi1-+0.json"


def compare(cell, path, local):
    manifest = json.loads(pinned(path/"complete.json",local["pool_sha256"]))["members"]
    proposal = local["selected"]
    rows = {n:json.loads(pinned(path/n,manifest[n])) for n in {ZERO,proposal}}
    terms = packing(cell.request,rows)
    chosen = proposal if terms[proposal]["well"] < terms[ZERO]["well"] else ZERO
    return dict(original=ZERO, local=proposal, guarded=chosen, contacts=terms), rows


def score_arms(cell, residue, rows, choices):
    reference = extract_reference(cell)
    assignments = [reference]
    if residue in {"PHE","TYR"}:
        assignments.append(secondary_phe_reference(reference))
    values = {}
    for name,row in rows.items():
        atoms = observations(row["rounded"])
        distances = [measure_heavy_holdout(cell.request,atoms,r)[1] for r in assignments]
        values[name] = dict(exact=distances[0], physical=min(distances))
    return {arm:values[choices[arm]] for arm in ("original","local","guarded")}


def run(output):
    if git("status", "--porcelain"):
        raise ValueError("dirty research revision")
    evidence = OwnedRun(output)
    evidence.write("snapshot.json", dict(commit=git("rev-parse","HEAD"), cohorts=COHORTS))
    decisions, ready = {}, {}
    for group, (folder,pin,parent) in COHORTS.items():
        base = ROOT / folder
        parent_pin = load(base,pin,"snapshot.json")["source"]
        ledger = load(ROOT / parent,parent_pin,"snapshot.json")["ledger"]
        states = load(base,pin,"decisions.json")
        decisions[group] = {}
        for case, state in states.items():
            if not ledger[case].get("admitted"):
                decisions[group][case] = state
                continue
            site = ledger[case]["site"]
            residue, = site["targets"]
            cell = prepare_cell(site,dict(parent=residue,state=residue),MASKS[residue].split("-"),None)
            choices = decisions[group][case] = {}
            for role, local in state.items():
                path = base / f"{case}-{role}"
                choices[role], rows = compare(cell,path,local)
                ready[group,case,role] = cell,residue,rows
    evidence.write("decisions.json",decisions)
    scores = {}
    for (group,case,role),(cell,residue,rows) in ready.items():
        choices = decisions[group][case][role]
        scores.setdefault(group,{}).setdefault(case,{})[role] = score_arms(cell,residue,rows,choices)
    evidence.write("scores.json",scores)
    evidence.write("complete.json",dict(members=dict(evidence.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    run(parser.parse_args().output)
