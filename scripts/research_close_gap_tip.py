"""Private right-junction torsion closure of a generated tip without a structural donor."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from scipy.spatial.distance import cdist
from scipy.spatial.transform import Rotation

from dvbfixer.model.diffusion.contract import AtomIdentity
from dvbfixer.model.diffusion.runner_refinement import rewrite_generated_coordinates
from scripts.natural_gap_input import coordinates, key, xyz


def unit(v):
    return v / np.linalg.norm(v)


def close_tip(source, request, out):
    report = json.loads((source/"refined-protein.validation.json").read_text())
    issues = [i for i in report["request_geometry"]["issues"] if i["residues"]]
    if len(issues)!=1 or issues[0]["category"]!="non_planar_amide":
        raise ValueError("Expected one localized non-planar amide")
    left, right = issues[0]["residues"]
    gap, = [g for g in request["gaps"] if g["right_anchor"]==right and g["generated_residues"][-1]==left]
    def residue(row):
        return row["chain"],row["residue_number"],row["insertion_code"]
    selected = list(map(residue,gap["generated_residues"][-3:]))
    anchor = residue(right)
    if len(selected)!=3:
        raise ValueError("Three generated residues required")
    text = (source/"refined-assembly.pdb").read_text()
    lines = coordinates(text.splitlines(True))
    if any(key(l)[:3] in [*selected,anchor] and l[17:20]=="PRO" for l in lines):
        raise ValueError("Proline closure not supported by this trans-only pilot")
    all_points = {key(l):np.array(xyz(l)) for l in lines}
    keys = [k for k in all_points if k[:3] in selected]
    mobile = np.array([all_points[k] for k in keys])
    n,ca = [all_points[(*anchor,name)] for name in ("N","CA")]
    end = [keys.index((*selected[-1],name)) for name in ("CA","C","O")]
    pivots = []
    for j,res in enumerate(selected):
        for first,second,turn in (("N","CA","phi"),("CA","C","psi")):
            mask = [i for i,k in enumerate(keys) if k[:3] in selected[j+1:] or
                    (k[:3]==res and (k[3] not in {"N","CA"} if turn=="phi" else k[3]=="O"))]
            pivots.append((keys.index((*res,first)),keys.index((*res,second)),mask))
    def rotated(angles):
        pts = mobile.copy()
        for angle,(a,b,mask) in zip(angles,pivots,strict=True):
            rot = Rotation.from_rotvec(angle*unit(pts[b]-pts[a]))
            pts[mask] = pts[a]+rot.apply(pts[mask]-pts[a])
        return pts
    # Local nonbonded surroundings only; no coordinate correspondences to other chains.
    env_keys = [k for k,v in all_points.items() if k[:3] not in selected
                and np.min(np.linalg.norm(mobile-v,axis=1))<10.]
    env = np.array([all_points[k] for k in env_keys])
    pairs = cdist(mobile,env)<9.
    upstream = residue(gap["generated_residues"][-4] if len(gap["generated_residues"])>3 else gap["left_anchor"])
    for i,k in enumerate(keys):
        for j,h in enumerate(env_keys):
            if (k[:3],h[:3]) in ((selected[-1],anchor),(selected[0],upstream)):
                early,late = (k,h) if h[:3]==anchor else (h,k)
                if early[3] in {"C","CA","O"} and late[3] in {"N","CA"}:
                    pairs[i,j] = False
    internal_pairs = [(i,j) for i,k in enumerate(keys) for j,h in enumerate(keys)
                      if selected.index(h[:3])-selected.index(k[:3])>=2]
    ii,jj = np.array(internal_pairs).T
    def residual(angles):
        pts = rotated(angles)
        alpha,c,o = pts[end]
        axis = unit(n-c)
        v,w = unit(alpha-c),unit(ca-n)
        cross1 = unit(np.cross(v,axis))
        cross2 = unit(np.cross(w,axis))
        return np.r_[(np.linalg.norm(n-c)-1.33)/.04,
                     (v@axis-np.cos(np.deg2rad(117.5)))/.06,
                     ((-axis)@w-np.cos(np.deg2rad(122.5)))/.06,
                     (unit(o-c)@axis-np.cos(np.deg2rad(122.5)))/.06,
                     (cross1+cross2)/.08,
                     np.maximum(3.1-cdist(pts,env)[pairs],0)/.25,
                     np.maximum(3.1-np.linalg.norm(pts[ii]-pts[jj],axis=1),0)/.25,
                     .15*angles]
    starts = [np.zeros(len(pivots))]
    starts.extend(np.random.default_rng(17).uniform(-1.,1.,size=(8,len(pivots))))
    solutions = [least_squares(residual,start,bounds=(-np.pi,np.pi),max_nfev=200) for start in starts]
    best = min(solutions,key=lambda sol:sol.cost)
    returned = {AtomIdentity(*k):v for k,v in zip(keys,rotated(best.x),strict=True)}
    for part in ("assembly","protein"):
        (out/f"start-{part}.pdb").write_text(rewrite_generated_coordinates(
            (source/f"refined-{part}.pdb").read_text(),returned))
    (out/"closure.json").write_text(json.dumps(dict(junction=issues[0],mobile=keys,angles_rad=best.x.tolist(),
        costs=[s.cost for s in solutions],donor=None),indent=2))


if __name__=="__main__":
    source,request,out = map(Path,sys.argv[1:])
    close_tip(source,json.loads(request.read_text()),out)
