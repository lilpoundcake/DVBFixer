"""Read-only numerical sensitivity check on already selected phenyl poses."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from scripts.chemical_reconstruction_aromatic_diagnosis import observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS,pinned
from scripts.chemical_reconstruction_cycle_runner import prepare_cell
from scripts.chemical_reconstruction_phenyl_naming import naming_choice

from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.measurement import torsion_degrees


def audit(output,cohort,pin):
    evidence = OwnedRun(output)
    evidence.write("source.json",dict(pin=pin,cohort=str(cohort)))
    members = json.loads(pinned(cohort/"complete.json",pin))["members"]
    snapshot = json.loads(pinned(cohort/"snapshot.json",members["snapshot.json"]))
    decisions = json.loads(pinned(cohort/"decisions.json",members["decisions.json"]))
    retained = {"distal":{"CB","CG","CZ"}, "fixed-cg":{"CB","CG"}, "whole":set()}[snapshot.get("mask_type","distal")]
    results = {}
    for case,state in decisions.items():
        if not state.get("selected") or "choice" not in state:
            continue
        site = snapshot["ledger"][case]["site"]
        residue, = site["targets"]
        mask = [a for a in MASKS[residue].split("-") if a not in retained]
        cell = prepare_cell(site,dict(parent=residue,state=residue),mask,None)
        path = cohort/case
        pool = json.loads(pinned(path/"complete.json",state["pool_sha256"]))["members"]
        name = state["selected"]
        row = json.loads(pinned(path/name,pool[name]))
        points = {o.identity.name:o.position for o in cell.request.observations if o.identity.component in cell.request.targets}
        points.update({o.identity.name:o.position for o in observations(row["raw"])})
        # A global translation and rotations about each coordinate axis must
        # preserve the physical dihedrals; no geometry selection or scoring.
        original = np.array([points[n] for n in ("CA","CB","CG","CD1","CD2")])
        frames = {"original":original,"translated":original+np.array([10.,-7.,3.])}
        for axis in ("x","y","z"):
            frames[axis] = Rotation.from_euler(axis,45,degrees=True).apply(original)
        result = {}
        for frame,xyz in frames.items():
            angles = [torsion_degrees(tuple(map(tuple,xyz[[0,1,2,i]].tolist()))) for i in (3,4)]
            result[frame] = dict(chi2=angles,choice=naming_choice(*angles))
        if result["original"]["choice"] != state["choice"]:
            raise ValueError("unreproduced original choice: "+case)
        results[case] = result
    evidence.write("frames.json",results)
    evidence.write("complete.json",dict(members=dict(evidence.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("cohort",type=Path)
    parser.add_argument("pin")
    audit(**vars(parser.parse_args()))
