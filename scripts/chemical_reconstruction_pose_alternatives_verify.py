"""Verify sealed primary/alternative bundles without running the constructor."""
from __future__ import annotations

import argparse
import json
import math
import re
from pathlib import Path

import numpy as np

from scripts.chemical_reconstruction_aromatic_diagnosis import observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS, pinned
from scripts.chemical_reconstruction_aromatic_ranking import rank_accepted
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_pose_alternatives import CATALOG_SOURCE, HISTORICAL_PIN, HISTORICAL_POOL, PHYSICAL_PIN, PIN, ROOT, choose

from dvbfixer.chemical_reconstruction.cycle_contract import compile_cycle_problem
from dvbfixer.chemical_reconstruction.cycle_s1_admission import compile_s1_admission
from dvbfixer.chemical_reconstruction.cycle_source import bind_cycle_source
from dvbfixer.chemical_reconstruction.cycle_source_intrinsic import PlacementSource, read_source_intrinsic
from dvbfixer.chemical_reconstruction.cycle_source_pose_audit import audit_source_return
from dvbfixer.chemical_reconstruction.cycle_topology_plan import compile_cycle_topology_plan


def verify(output, pin):
    members = json.loads(pinned(output / "complete.json", pin))["members"]

    def load(name):
        return json.loads(pinned(output / name, members[name]))

    snapshot = load("snapshot.json")
    physical = snapshot.get("pose_policy") == "physical-ring-plane"
    historical = snapshot.get("historical_pool") == HISTORICAL_PIN
    base = HISTORICAL_POOL if historical else output
    folder, source_pin = ("physical-alternatives-sources-01", PHYSICAL_PIN) if physical and not historical else ("pose-alternatives-sources-01", PIN)
    if physical and not historical and snapshot["ledger_sha256"] == CATALOG_SOURCE[1]:
        folder, source_pin = CATALOG_SOURCE
    ledger = json.loads(pinned(ROOT / folder / "final.json", source_pin))
    states, scores = load("decisions.json"), load("scores.json")
    if snapshot["ledger_sha256"] != source_pin or snapshot["ledger"] != ledger or states.keys() != ledger.keys():
        raise ValueError("enrollment mismatch")
    scored = set()
    for case, entry in ledger.items():
        state = states[case]
        if not entry.get("admitted"):
            if state != {"excluded": entry["error"]}:
                raise ValueError(f"{case}: exclusion changed")
            continue
        if "error" in state:
            continue
        site = entry["site"]
        residue, = site["targets"]
        cell = prepare_cell(site, dict(parent=residue, state=residue), MASKS[residue].split("-"), None)
        problem = compile_cycle_problem(cell.request, cell.anchors)
        metadata = bind_cycle_source(problem, cell.prepared)
        topology = compile_cycle_topology_plan(problem)
        source = PlacementSource(problem, cell.prepared, metadata, topology, compile_s1_admission(problem, topology))
        intrinsic = base / (case + "-intrinsic")
        pinned(intrinsic / "manifest.json", state["intrinsic_sha256"])
        branches = read_source_intrinsic(source, intrinsic)
        pool = base / case
        files = json.loads(pinned(pool / "complete.json", state["pool_sha256"]))["members"]
        rows = {name: json.loads(pinned(pool / name, digest)) for name, digest in files.items()}
        ranking = rank_accepted(cell.request, rows.items())
        roles, top3 = choose(ranking, residue if physical else None)
        if roles != state["roles"] or top3 != state["top3"] or len(ranking["candidates"]) != state["eligible"]:
            raise ValueError(f"{case}: ranking mismatch")
        bundle = load(case + "-poses.json")
        if physical:
            pairs = [["CD1", "CD2"], ["CE1", "CE2"]] if residue in {"PHE", "TYR"} else []
            if bundle["coupled_equivalent_name_pairs"] != pairs:
                raise ValueError(f"{case}: name annotation mismatch")
        if bundle["request"] != cell.request.digest or bundle["poses"].keys() != roles.keys():
            raise ValueError(f"{case}: bundle request or roles mismatch")
        for role, name in roles.items():
            if bundle["poses"][role] != dict(label=name, member_sha256=files[name], rounded=rows[name]["rounded"]):
                raise ValueError(f"{case}: payload mismatch")
        if not roles:
            continue
        reference = {o.identity: o.position for o in extract_reference(cell)}
        rmsd = {}
        for name in set(top3) | set(roles.values()):
            row = rows[name]
            raw, rounded = observations(row["raw"]), observations(row["rounded"])
            label = re.fullmatch(re.escape(case) + r"-(\d+)-([0-7])-geometric(?:-ring[+-]\d+)?\.json", name)
            if label is None:
                raise ValueError(f"{case}: unrecognized geometric label")
            branch, seed = map(int, label.groups())
            _, findings = audit_source_return(source, branches[branch].solver, seed, np.asarray(row["x"]), raw, rounded)
            if findings or row["findings"] or row["status"] != "accepted":
                raise ValueError(f"{case}: pose failed readback: {findings}")
            if len(rounded) != len(reference) or {o.identity for o in rounded} != reference.keys():
                raise ValueError(f"{case}: generated atom identities changed")
            rmsd[name] = math.sqrt(math.fsum(math.dist(o.position, reference[o.identity])**2 for o in rounded) / len(rounded))
        expected = {role: rmsd[name] for role, name in roles.items()}
        result = scores[case]
        comparisons = [(min(expected.values()), result["best_returned"]), (min(rmsd[n] for n in top3), result["best_top3"])]
        comparisons.extend((value, result["by_role"][role]) for role, value in expected.items())
        if result["by_role"].keys() != expected.keys() or any(
            not math.isclose(a, b, rel_tol=0, abs_tol=1e-12) for a, b in comparisons
        ):
            raise ValueError(f"{case}: score mismatch")
        scored.add(case)
    if scored != scores.keys():
        raise ValueError("scored denominator mismatch")
    print(f"Verified {len(scored)} scored sites from {len(ledger)} screens.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("pin")
    verify(**vars(parser.parse_args()))
