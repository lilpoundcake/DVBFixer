"""Secondary diagnostic on sealed predictions. Never changes names or roles."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_diagnosis import observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS, pinned
from scripts.chemical_reconstruction_aromatic_union import secondary_phe_reference
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell

from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.heldout_scoring import measure_heavy_holdout


def evaluate(cohort, pin, output):
    members = json.loads(pinned(cohort / "complete.json", pin))["members"]

    def load(name):
        return json.loads(pinned(cohort / name, members[name]))

    ledger = load("snapshot.json")["ledger"]
    scores = load("scores.json")
    evidence = OwnedRun(output)
    evidence.write("source.json", dict(pin=pin, cohort=str(cohort)))
    results = {}
    for case, score in scores.items():
        site = ledger[case]["site"]
        residue, = site["targets"]
        cell = prepare_cell(site, dict(parent=residue, state=residue), MASKS[residue].split("-"), None)
        reference = extract_reference(cell)
        phenyl = residue in {"PHE", "TYR"}
        exchanged = secondary_phe_reference(reference) if phenyl else reference
        bundle = load(case + "-poses.json")
        primary = observations(bundle["poses"]["primary"]["rounded"])
        by_role = {}
        for role, record in bundle["poses"].items():
            pose = observations(record["rounded"])

            def distance(other):
                return measure_heavy_holdout(cell.request, pose, other)[1]

            exact = distance(reference)
            if exact != score["by_role"][role]:
                raise ValueError(f"{case}: primary endpoint drift")
            named_separation = distance(primary)
            by_role[role] = dict(
                exact=exact,
                symmetry_minimum=min(exact, distance(exchanged)) if phenyl else exact,
                separation_from_primary=named_separation,
                symmetry_minimum_separation=min(named_separation, distance(secondary_phe_reference(primary)))
                if phenyl else named_separation,
            )
        results[case] = by_role
    evidence.write("diagnostic.json", results)
    evidence.write("complete.json", dict(members=dict(evidence.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cohort", type=Path)
    parser.add_argument("pin")
    parser.add_argument("output", type=Path)
    evaluate(**vars(parser.parse_args()))
