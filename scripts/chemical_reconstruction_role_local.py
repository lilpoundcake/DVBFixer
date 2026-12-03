"""Private local χ1 search within each of the sealed physical-pose roles."""
from __future__ import annotations

import argparse
import traceback
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_comparison import git
from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS, pinned
from scripts.chemical_reconstruction_aromatic_union import secondary_phe_reference
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_distal_planes import load
from scripts.chemical_reconstruction_local_chi1 import build_local
from scripts.chemical_reconstruction_pose_alternatives import HISTORICAL_POOL

from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.heldout_scoring import measure_heavy_holdout

SOURCE_PIN = "1f1e4591ab310153beac1a9219ff92dea00501679435fcda5cf7ca499f6601e2"


def run(output, transfer=False):
    if git("status", "--porcelain"):
        raise ValueError("local role search requires frozen code")
    base = ROOT / ("physical-alternatives-replay-01" if transfer else "physical-alternatives-03")
    pin = "d18bd365cbda517c9e4c1fed8d3fd6602365c923bf126b8a05bfdf798b9c5f23" if transfer else SOURCE_PIN
    pool_base = HISTORICAL_POOL if transfer else base
    ledger = load(base, pin, "snapshot.json")["ledger"]
    parents = load(base, pin, "decisions.json")
    evidence = OwnedRun(output)
    evidence.write("snapshot.json", dict(commit=git("rev-parse","HEAD"), source=pin))
    states, ready = {}, {}
    for case, parent in parents.items():
        if not parent.get("roles"):
            states[case] = parent
            continue
        site = ledger[case]["site"]
        residue, = site["targets"]
        cell = prepare_cell(site, dict(parent=residue, state=residue), MASKS[residue].split("-"), None)
        intrinsic = pool_base / (case+"-intrinsic")
        pinned(intrinsic / "manifest.json", parent["intrinsic_sha256"])
        roles = states[case] = {}
        for role, name in parent["roles"].items():
            path = output / f"{case}-{role}"
            try:
                row = load(pool_base / case, parent["pool_sha256"], name)
                roles[role] = build_local(cell, residue, case, name, row, intrinsic, path)
                ready[case,role] = cell, path, residue
            except Exception:
                roles[role] = dict(error=traceback.format_exc())
    evidence.write("decisions.json", states)
    scores = {}
    for (case,role),(cell,path,residue) in ready.items():
        state = states[case][role]
        ref = extract_reference(cell)
        assignments = [ref,secondary_phe_reference(ref)] if residue in {"PHE","TYR"} else [ref]
        values = {}
        for label in state["eligible"]:
            atoms = observations(load(path,state["pool_sha256"],label)["rounded"])
            distances = [measure_heavy_holdout(cell.request,atoms,r)[1] for r in assignments]
            values[label] = dict(exact=distances[0], physical=min(distances))
        scores.setdefault(case,{})[role] = dict(original=values["chi1-+0.json"],
            selected=values[state["selected"]], best={k:min(v[k] for v in values.values()) for k in ("exact","physical")})
    evidence.write("scores.json",scores)
    evidence.write("complete.json",dict(members=dict(evidence.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--transfer",action="store_true",help="Repeat on all roles of the sealed physical replay")
    run(**vars(parser.parse_args()))
