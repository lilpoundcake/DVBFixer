"""Verify naming from the sealed candidate pools, without calling a builder."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_diagnosis import observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS, pinned
from scripts.chemical_reconstruction_aromatic_ranking import rank_accepted
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_phenyl_precision import guarded_sign

from dvbfixer.chemical_reconstruction.cycle_audit import measure_cycle_geometry, round_cycle_additions
from dvbfixer.chemical_reconstruction.cycle_contract import compile_cycle_problem
from dvbfixer.chemical_reconstruction.cycle_source import bind_cycle_source
from dvbfixer.chemical_reconstruction.measurement import torsion_degrees


def verify(output,pin):
    members = json.loads(pinned(output/"complete.json",pin))["members"]
    def load(name):
        return json.loads(pinned(output/name,members[name]))
    snapshot = load("snapshot.json")
    ledger = snapshot["ledger"]
    retained = {"distal":{"CB","CG","CZ"}, "fixed-cg":{"CB","CG"}, "whole":set()}[snapshot.get("mask_type","distal")]
    decisions,scores = load("decisions.json"),load("scores.json")
    scored = set()
    if ledger.keys() != decisions.keys():
        raise ValueError("enrollment mismatch")
    for case,entry in ledger.items():
        state = decisions[case]
        if not entry.get("admitted"):
            if state != {"excluded":entry["error"]}:
                raise ValueError("screening mismatch: "+case)
            continue
        if "error" in state:
            continue
        site = entry["site"]
        residue, = site["targets"]
        mask = [a for a in MASKS[residue].split("-") if a not in retained]
        cell = prepare_cell(site,dict(parent=residue,state=residue),mask,None)
        path = output/case
        pool = json.loads(pinned(path/"complete.json",state["pool_sha256"]))["members"]
        rows = {n:json.loads(pinned(path/n,h)) for n,h in pool.items()}
        decision = rank_accepted(cell.request,rows.items())
        name = decision["ranked"]
        if name != state["selected"] or len(decision["candidates"]) != state["eligible"]:
            raise ValueError("geometry selection mismatch: "+case)
        if name is None:
            continue
        selected = rows[name]
        named = load(case+"-naming.json")
        known = {o.identity.name:o.position for o in cell.request.observations if o.identity.component in cell.request.targets}
        original = {o.identity.name:o.position for o in observations(selected["raw"])}
        if set(mask) != original.keys() or known.keys() & original.keys():
            raise ValueError("fixed atom or mask mismatch")
        points = known | original
        angles = [torsion_degrees((points["CA"],points["CB"],points["CG"],original[n])) for n in ("CD1","CD2")]
        change = not -90 <= angles[0] < 90 and -90 <= angles[1] < 90
        choice = "exchange" if change else "keep" if -90 <= angles[0] < 90 else "neither-in-range"
        if state["choice"] != choice or angles != state["chi2"]:
            raise ValueError("source-only naming mismatch")
        if "rounded_choice" in state:
            pts = known | {o.identity.name:o.position for o in observations(selected["rounded"])}
            rounded_angles = [torsion_degrees(tuple(pts[n] for n in ("CA","CB","CG",tip))) for tip in ("CD1","CD2")]
            within = [-90 <= angle < 90 for angle in rounded_angles]
            expected = "keep" if within[0] else "exchange" if within[1] else "neither-in-range"
            if expected != state["rounded_choice"] or rounded_angles != state["rounded_chi2"]:
                raise ValueError("rounding sensitivity diagnostic mismatch")
        mapping = {"CD1":"CD2","CD2":"CD1","CE1":"CE2","CE2":"CE1"} if change else {}
        problem = compile_cycle_problem(cell.request,cell.anchors)
        metadata = bind_cycle_source(problem,cell.prepared)
        passed = True
        for phase in ("raw","rounded"):
            before = {o.identity.name:o.position for o in observations(selected[phase])}
            after = observations(named[phase])
            if {o.identity.name:o.position for o in after} != {mapping.get(n,n):p for n,p in before.items()}:
                raise ValueError("name exchange changed coordinates: "+case)
            passed &= measure_cycle_geometry(problem,cell.prepared,metadata,after,phase=phase).passed
        if passed != state["named_geometry_passed"] or round_cycle_additions(observations(named["raw"])) != observations(named["rounded"]):
            raise ValueError("re-audit mismatch: "+case)
        ref = {o.identity:o.position for o in extract_reference(cell)}
        arms = {"original":selected}
        if passed:
            arms["convention"] = named
        if snapshot.get("replication"):
            signs = [guarded_sign([points[n] for n in ("CA","CB","CG",tip)]) for tip in ("CD1","CD2")]
            if signs != state["signs"] or (signs==[-1,1]) != state["guarded_exchange"]:
                raise ValueError("precision guard mismatch")
            if signs != [-1,1] or passed:
                arms["guarded"] = named if signs == [-1,1] else selected
        if scores[case].keys() != arms.keys():
            raise ValueError("arm coverage mismatch")
        for arm,row in arms.items():
            atoms = observations(row["rounded"])
            if {o.identity for o in atoms} != ref.keys():
                raise ValueError("RMSD mask mismatch")
            value = math.sqrt(math.fsum(math.dist(o.position,ref[o.identity])**2 for o in atoms)/len(atoms))
            if not math.isclose(value,scores[case][arm],abs_tol=1e-12,rel_tol=0):
                raise ValueError("RMSD mismatch: "+case)
        scored.add(case)
    if scored != scores.keys():
        raise ValueError("scored denominator mismatch")
    print(f"Verified geometry selections, assignments and RMSDs for {len(scored)} sites.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("pin")
    verify(**vars(parser.parse_args()))
