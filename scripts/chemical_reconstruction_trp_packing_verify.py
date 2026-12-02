"""Verify a pinned packing run against its pools without constructing poses."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_diagnosis import observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS, pinned
from scripts.chemical_reconstruction_aromatic_ranking import rank_accepted
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_trp_packing import HISTORICAL

from dvbfixer.chemical_reconstruction.heldout_scoring import measure_heavy_holdout
from dvbfixer.chemical_reconstruction.steric_ranking import compile_steric_context


def verify(output, pin):
    members = json.loads(pinned(output/"complete.json",pin))["members"]
    snapshot, decisions, scores = (
        json.loads(pinned(output/name,members[name]))
        for name in ("snapshot.json","decisions.json","scores.json")
    )
    if decisions.keys() != snapshot["sites"].keys():
        raise ValueError("coverage mismatch")
    scored = set()
    for case, decision in decisions.items():
        if "error" in decision:
            continue
        path = (HISTORICAL if snapshot["historical"] else output)/(case+"-starts")
        pool = json.loads(pinned(path/"complete.json",decision["pool_sha256"]))["members"]
        rows = {name:json.loads(pinned(path/name,digest)) for name,digest in pool.items()}
        site = snapshot["sites"][case]
        residue, = site["targets"]
        cell = prepare_cell(site,dict(parent=residue,state=residue),MASKS[residue].split("-"),None)
        frozen = rank_accepted(cell.request,rows.items())
        contacts = decision["contacts"]
        if contacts.keys() != frozen["candidates"].keys() or frozen["ranked"] != decision["choices"]["frozen"]:
            raise ValueError("accepted labels or baseline mismatch")
        pairs = [(a,b,r) for a,b,r in compile_steric_context(cell.request).pairs if a.component != b.component]
        fixed = {o.identity:o.angstrom for o in cell.request.observations}
        distances = {}
        ref = extract_reference(cell)
        for n,terms in contacts.items():
            points = fixed | {a.identity:a.position for a in observations(rows[n]["raw"])}
            sixth = [(r/math.dist(points[a],points[b]))**6 for a,b,r in pairs]
            well = math.fsum(x*x-2*x for x in sixth)
            repulsion = math.fsum(max(0,x-1)**2 for x in sixth)
            if not all(math.isclose(terms[t],v,rel_tol=1e-12,abs_tol=1e-12)
                       for t,v in (("well",well),("repulsion",repulsion))):
                raise ValueError("contact arithmetic mismatch: "+n)
            distances[n] = measure_heavy_holdout(cell.request,observations(rows[n]["rounded"]),ref)[1]
        for term in ("well","repulsion"):
            winner = min(contacts, default=None, key=lambda n: (
                contacts[n][term],frozen["candidates"][n]["total"],rows[n]["objective"],rows[n]["movement"],n))
            if winner != decision["choices"][term]:
                raise ValueError("selection mismatch: "+case)
        if distances:
            scored.add(case)
            recovered = {arm:distances[n] for arm,n in decision["choices"].items()}
            if scores[case] != recovered | {"best_available":min(distances.values())}:
                raise ValueError("RMSD mismatch: "+case)
    if scores.keys() != scored:
        raise ValueError("scored denominator mismatch")
    print(f"Verified {len(scored)}/{len(decisions)} scored sites")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("pin")
    verify(**vars(parser.parse_args()))
