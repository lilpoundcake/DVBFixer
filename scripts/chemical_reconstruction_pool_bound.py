"""Compare sealed physical predictions to the best eligible geometry after selection."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_diagnosis import observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS, pinned
from scripts.chemical_reconstruction_aromatic_union import secondary_phe_reference
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell

from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun


def evaluate(cohort, pin, output):
    members = json.loads(pinned(cohort / "complete.json", pin))["members"]

    def load(name):
        return json.loads(pinned(cohort / name, members[name]))

    snapshot = load("snapshot.json")
    if snapshot.get("pose_policy") != "physical-ring-plane" or snapshot.get("historical_pool"):
        raise ValueError("expected a sealed, self-contained physical-pose run")
    states, scores = load("decisions.json"), load("scores.json")
    evidence = OwnedRun(output)
    evidence.write("source.json", dict(cohort=str(cohort), pin=pin))
    results = {}
    for case, score in scores.items():
        site = snapshot["ledger"][case]["site"]
        residue, = site["targets"]
        cell = prepare_cell(site, dict(parent=residue, state=residue), MASKS[residue].split("-"), None)
        reference = extract_reference(cell)
        assignments = [reference]
        if residue in {"PHE", "TYR"}:
            assignments.append(secondary_phe_reference(reference))
        targets = [{o.identity: o.position for o in ref} for ref in assignments]
        state = states[case]
        path = cohort / case
        files = json.loads(pinned(path / "complete.json", state["pool_sha256"]))["members"]
        physical, exact = {}, {}
        for name, digest in files.items():
            row = json.loads(pinned(path / name, digest))
            if row["status"] != "accepted":
                continue
            atoms = observations(row["rounded"])
            if row["findings"] or len(atoms) != len(reference) or {a.identity for a in atoms} != targets[0].keys():
                raise ValueError(f"{case}: eligible row or mask mismatch")
            rmsds = [math.sqrt(math.fsum(math.dist(a.position, ref[a.identity])**2 for a in atoms)/len(atoms))
                     for ref in targets]
            exact[name] = rmsds[0]
            physical[name] = min(rmsds)
        roles = state["roles"]
        if len(physical) != state["eligible"] or any(
            not math.isclose(score["by_role"][role], exact[n], abs_tol=1e-12, rel_tol=0) for role, n in roles.items()
        ):
            raise ValueError(f"{case}: eligibility or exact endpoint drift")
        best = min(physical, key=lambda n: (physical[n], n))
        results[case] = dict(primary=physical[roles["primary"]], returned=min(physical[n] for n in roles.values()),
                             pool=physical[best], best_label=best, eligible=len(physical))
    evidence.write("bounds.json", results)
    evidence.write("complete.json", dict(members=dict(evidence.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cohort", type=Path)
    parser.add_argument("pin")
    parser.add_argument("output", type=Path)
    evaluate(**vars(parser.parse_args()))
