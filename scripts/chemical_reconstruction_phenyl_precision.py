"""Private post-hoc check: can PDB rounding change the sign of cos(χ2)?"""
from __future__ import annotations

import argparse
import json
import math
from fractions import Fraction
from pathlib import Path

from scripts.chemical_reconstruction_aromatic_diagnosis import observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS,pinned
from scripts.chemical_reconstruction_cycle_runner import prepare_cell
from scripts.chemical_reconstruction_distal_planes import load

from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun


def norm_upper(vector):
    """Round sqrt of an exact squared norm upward to a multiple of 2^-64."""
    square = sum(v*v for v in vector)
    scaled = square * (1 << 128)
    floor = math.isqrt(scaled.numerator//scaled.denominator)
    return Fraction(floor + (floor*floor != scaled),1 << 64)


def cross(a,b):
    return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3))


def guarded_sign(points):
    """Sign valid throughout a Cartesian ±0.0005 Å box around each atom."""
    a,b,c,d = [tuple(map(Fraction,p)) for p in points]
    def subtract(u,v):
        return tuple(i-j for i,j in zip(u,v,strict=True))
    x,y,z = subtract(a,b),subtract(c,b),subtract(d,c)
    n,m = cross(x,y),cross(z,y)
    dot = sum(i*j for i,j in zip(n,m,strict=True))
    # Each difference of two displacement vectors has norm <= sqrt(3)*0.001 Å.
    epsilon = norm_upper((Fraction(1,1000),)*3)
    dn = epsilon*(norm_upper(x)+norm_upper(y))+epsilon**2
    dm = epsilon*(norm_upper(z)+norm_upper(y))+epsilon**2
    bound = norm_upper(n)*dm + norm_upper(m)*dn + dn*dm
    return 1 if dot > bound else -1 if dot < -bound else 0


def evaluate(output,cohort,pin):
    evidence = OwnedRun(output)
    evidence.write("source.json",dict(pin=pin,cohort=str(cohort)))
    snapshot = load(cohort,pin,"snapshot.json")
    states = load(cohort,pin,"decisions.json")
    retain = {"distal":{"CB","CG","CZ"},"whole":set(),"fixed-cg":{"CB","CG"}}[snapshot.get("mask_type","distal")]
    decisions = {}
    for case,state in states.items():
        if "choice" not in state:
            continue
        site = snapshot["ledger"][case]["site"]
        residue, = site["targets"]
        mask = [n for n in MASKS[residue].split("-") if n not in retain]
        cell = prepare_cell(site,dict(parent=residue,state=residue),mask,None)
        path = cohort/case
        members = json.loads(pinned(path/"complete.json",state["pool_sha256"]))["members"]
        n = state["selected"]
        row = json.loads(pinned(path/n,members[n]))
        points = {o.identity.name:o.position for o in cell.request.observations if o.identity.component in cell.request.targets}
        points.update({o.identity.name:o.position for o in observations(row["raw"])})
        signs = [guarded_sign([points[a] for a in ("CA","CB","CG",tip)]) for tip in ("CD1","CD2")]
        exchange = signs == [-1,1]
        if exchange and state["choice"] != "exchange":
            raise ValueError("certified sign contradicts original choice")
        decisions[case] = dict(signs=signs,exchange=exchange)
    evidence.write("decisions.json",decisions)
    # Each assignment is exactly one of the two already re-audited alternatives.
    prior = load(cohort,pin,"scores.json")
    scores = {k:prior[k].get("convention" if v["exchange"] else "original") for k,v in decisions.items()}
    evidence.write("scores.json",scores)
    evidence.write("complete.json",dict(members=dict(evidence.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("cohort",type=Path)
    parser.add_argument("pin")
    evaluate(**vars(parser.parse_args()))
