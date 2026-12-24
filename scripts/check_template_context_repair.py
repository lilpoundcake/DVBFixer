"""Private pre-freeze control for template-built sidechains in a retained assembly."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist
from scipy.spatial.transform import Rotation

from dvbfixer.diagnose.geometry import VDW_RADII_ANGSTROM
from scripts.audit_anchor_calibration_grid import diagnose, finding_difference
from scripts.natural_gap_input import key, xyz


def run(source, axis, destination):
    destination.mkdir(exist_ok=False)
    lines = source.read_text().splitlines(True)
    records = {key(l): i for i, l in enumerate(lines) if l.startswith(("ATOM  ", "HETATM"))}
    new = {tuple(r["atom"]) for r in json.loads(axis.read_text()) if r["owner"] == "template"}
    original = destination / "without-additions.pdb"
    original.write_text("".join(l for i, l in enumerate(lines) if i not in {records[k] for k in new}))
    reference = diagnose(original, destination / "without-additions.json")
    before = diagnose(source, destination / "before.json")
    actions = []
    for residue in sorted({k[:3] for k in new}):
        mobile = sorted(k for k in new if k[:3] == residue)
        sidechain = {k for k in records if k[:3] == residue and k[3] not in {"N","CA","C","O","OXT","CB"}}
        if set(mobile) != sidechain or not all((*residue, a) in records for a in ("CA","CB")):
            continue
        # A rigid chi1 rotation is valid only for a complete distal subtree.
        if lines[records[mobile[0]]][17:20] not in {"GLU","LYS","LEU"}:
            continue
        ca, cb = (np.array(xyz(lines[records[(*residue, a)]])) for a in ("CA","CB"))
        start = np.array([xyz(lines[records[k]]) for k in mobile])
        neighbors = [k for k,i in records.items() if k[:3] != residue
                     and lines[i][76:78].strip() not in {"H","D"}
                     and np.linalg.norm(np.array(xyz(lines[i]))-cb) < 12]
        if not neighbors:
            continue
        points = np.array([xyz(lines[records[k]]) for k in neighbors])
        def radii(keys):
            return np.array([VDW_RADII_ANGSTROM[lines[records[k]][76:78].strip()] for k in keys])
        contact = radii(mobile)[:,None] + radii(neighbors)
        def score(coords):
            return np.sum(np.maximum(contact-cdist(coords,points)-0.4,0)**2)
        if np.max(contact-cdist(start,points)) < 0.9:
            continue
        direction = (cb-ca)/np.linalg.norm(cb-ca)
        best, best_score, angle = start, score(start), 0
        branches = [i for i,k in enumerate(mobile) if k[3] in {"CD1","CD2"}]
        leucine = lines[records[mobile[0]]][17:20] == "LEU"
        best_chi2 = 0
        for degrees in range(0,360,5):
            coords = cb + Rotation.from_rotvec(direction*np.deg2rad(degrees)).apply(start-cb)
            for chi2 in (range(0,360,10) if leucine else (0,)):
                proposal = coords.copy()
                if chi2:
                    cg = coords[mobile.index((*residue,"CG"))]
                    axis2 = (cg-cb)/np.linalg.norm(cg-cb)
                    proposal[branches] = cg + Rotation.from_rotvec(axis2*np.deg2rad(chi2)).apply(coords[branches]-cg)
                trial = score(proposal)
                if trial < best_score:
                    best, best_score, angle, best_chi2 = proposal, trial, degrees, chi2
        if angle or best_chi2:
            for k, point in zip(mobile,best,strict=True):
                i = records[k]
                lines[i] = lines[i][:30]+"".join(f"{v:8.3f}" for v in point)+lines[i][54:]
            actions.append(dict(residue=residue, chi1_delta_degrees=angle, chi2_delta_degrees=best_chi2, atoms=mobile))
    candidate = destination / "candidate.pdb"
    candidate.write_text("".join(lines))
    after = diagnose(candidate, destination / "after.json")
    def errors(findings):
        return [f["message"] for f in finding_difference(reference,findings) if f["severity"]=="ERROR"]
    report = dict(actions=actions, before_errors_due_to_additions=errors(before),
                  after_errors_due_to_additions=errors(after))
    (destination/"comparison.json").write_text(json.dumps(report,indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for argument in ("prepared","axis","output"):
        parser.add_argument(argument,type=Path)
    args = parser.parse_args()
    run(args.prepared,args.axis,args.output)
