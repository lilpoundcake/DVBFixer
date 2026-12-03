"""Post-selection lower bound for rigid χ1 rotation in the local ±30° interval."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from scripts.chemical_reconstruction_aromatic_diagnosis import observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS,pinned
from scripts.chemical_reconstruction_aromatic_union import secondary_phe_reference
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_distal_planes import load

from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun


def axial_bound(points, targets, axis):
    """Coordinates relative to CB, right-handed unit axis CA→CB."""
    parallel = np.outer(points @ axis, axis)
    radial = points-parallel
    tangent = np.cross(axis,radial)
    cosine = np.sum(radial*(targets-parallel))
    sine = np.sum(tangent*(targets-parallel))
    angle = max(-30.,min(30.,math.degrees(math.atan2(sine,cosine))))

    def at(offset):
        t = math.radians(offset)
        return parallel + math.cos(t)*radial + math.sin(t)*tangent

    delta = at(angle)-targets
    return angle, math.sqrt(np.sum(delta*delta)/len(points)), at


def evaluate(cohort,pin,output):
    snapshot = load(cohort,pin,"snapshot.json")
    states = load(cohort,pin,"decisions.json")
    scores = load(cohort,pin,"scores.json")
    evidence = OwnedRun(output)
    evidence.write("source.json",dict(pin=pin,cohort=str(cohort)))
    results = {}
    for case in scores:
        site = snapshot["ledger"][case]["site"]
        residue, = site["targets"]
        cell = prepare_cell(site,dict(parent=residue,state=residue),MASKS[residue].split("-"),None)
        local = states[case]["search"]
        directory = cohort/(case+"-local")
        files = json.loads(pinned(directory/"complete.json",local["pool_sha256"]))["members"]
        rows = {n:json.loads(pinned(directory/n,h)) for n,h in files.items()}
        atoms = observations(rows["chi1-+0.json"]["raw"])
        ca, = (o.position for o in cell.request.observations if o.identity.component in cell.request.targets and o.identity.name=="CA")
        cb, = (np.array(o.position) for o in atoms if o.identity.name=="CB")
        axis = cb-ca
        axis /= np.linalg.norm(axis)
        pts = np.array([a.position for a in atoms])-cb
        ref = extract_reference(cell)
        refs = [ref,secondary_phe_reference(ref)] if residue in {"PHE","TYR"} else [ref]
        minima = []
        feasible = []
        for assignment in refs:
            lookup = {o.identity:o.position for o in assignment}
            target = np.array([lookup[a.identity] for a in atoms])-cb
            angle, bound, at = axial_bound(pts,target,axis)
            minima.append((bound,angle))
            for n,row in rows.items():
                raw = {o.identity:o.position for o in observations(row["raw"])}
                generated = np.array([raw[a.identity] for a in atoms])-cb
                if np.max(np.abs(at(float(n[5:-5]))-generated))>1e-8:
                    raise ValueError(f"{case}: rigid-rotation control failed")
                if n in local["eligible"]:
                    feasible.append(math.sqrt(np.sum((generated-target)**2)/len(atoms)))
        best,angle = min(minima)
        grid = min(feasible)
        if best>grid+1e-10:
            raise ValueError("continuous lower bound exceeds sampled minimum")
        results[case] = dict(raw_bound=best,angle=angle,exact_bound=minima[0][0],raw_best_eligible=grid,
                             selected_offset=float(local["selected"][5:-5]))
    evidence.write("diagnostic.json",results)
    evidence.write("complete.json",dict(members=dict(evidence.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cohort",type=Path)
    parser.add_argument("pin")
    parser.add_argument("output",type=Path)
    evaluate(**vars(parser.parse_args()))
