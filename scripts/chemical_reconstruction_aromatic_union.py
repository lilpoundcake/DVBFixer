"""Reproduce the two sealed final selectors and rank their union; no generation."""
from __future__ import annotations

import argparse
import json
from dataclasses import replace
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS, pinned
from scripts.chemical_reconstruction_aromatic_ranking import rank_accepted
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_phe_trp_loss_diagnosis import PIN
from scripts.chemical_reconstruction_phe_trp_transfer import SITES

from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.heldout_scoring import measure_heavy_holdout


def secondary_phe_reference(reference):
    swap = {"CD1":"CD2", "CD2":"CD1", "CE1":"CE2", "CE2":"CE1"}
    if not swap.keys() <= {o.identity.name for o in reference}:
        raise ValueError("incomplete phenyl ring")
    return tuple(replace(o, identity=replace(o.identity, name=swap.get(o.identity.name,o.identity.name)))
                 for o in reference)


def run(output):
    directory = ROOT/"phe-trp-transfer-01"
    members = json.loads(pinned(directory/"complete.json", PIN))["members"]
    previous = json.loads(pinned(directory/"decisions.json", members["decisions.json"]))
    run = OwnedRun(output)
    decisions, cases = {}, {}
    for case, site in SITES.items():
        residue = site["residue"]
        cell = prepare_cell(site, dict(parent=residue,state=residue), MASKS[residue].split("-"), None)
        union, winners = {}, {}
        for arm in ("old-final","geometric-final"):
            path = directory/(case+"-"+arm)
            if case == "1AKI-PHE" and arm == "old-final":
                path = ROOT/"aromatic-ranking-lysozyme-01/PHE-placement"
                pinned(path/"manifest.json",site["previous_pin"])
            manifest = json.loads((path/"manifest.json").read_bytes())
            rows = {name:json.loads(pinned(path/name,digest)) for name,digest in manifest["members"].items()
                    if name.startswith("placement-")}
            decision = rank_accepted(cell.request, rows.items())
            original = previous[case][arm]
            if decision != original["ranking"]:
                raise ValueError("single-pool ranking mismatch")
            label = decision["ranked"]
            if label and rows[label]["rounded"] != original["rounded"]:
                raise ValueError("original rounded selection mismatch")
            winners[arm] = f"{arm}/{label}" if label else None
            union.update({f"{arm}/{name}":r for name,r in rows.items() if r["status"]=="accepted"})
        ranked = rank_accepted(cell.request, union.items())
        winners["union"] = ranked["ranked"]
        decisions[case] = dict(winners=winners, ranking=ranked)
        cases[case] = cell, {n:r["rounded"] for n,r in union.items()}
    run.write("decisions.json", decisions)
    scores = {}
    for case, (cell, coords) in cases.items():
        ref = extract_reference(cell)
        scores[case] = {}
        for arm, name in decisions[case]["winners"].items():
            if name is None:
                scores[case][arm] = None
                continue
            additions = observations(coords[name])
            exact = measure_heavy_holdout(cell.request, additions, ref)[1]
            row = scores[case][arm] = dict(exact=exact)
            if case.endswith("-PHE"):
                swapped = measure_heavy_holdout(cell.request, additions, secondary_phe_reference(ref))[1]
                row.update(symmetry_min=min(exact,swapped), swapped=swapped)
    run.write("scores.json", scores)
    run.write("complete.json",dict(members=dict(run.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    run(parser.parse_args().output)
