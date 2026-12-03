"""Post-selection diagnostic: rotate sealed indoles to the deposited torsions."""
import argparse
import math
import re
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import MASKS
from scripts.chemical_reconstruction_cycle_runner import extract_reference, prepare_cell
from scripts.chemical_reconstruction_distal_planes import load
from scripts.chemical_reconstruction_indole_template import PANELS

from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.measurement import torsion_degrees


def torsions(points):
    return [torsion_degrees(tuple(points[name] for name in names)) for names in
            (("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD1"))]


def rotated(points, ca, cb, cg, chi1, chi2):
    def turn(coords, pivot, axis, degrees):
        rotation = Rotation.from_rotvec(axis * (math.radians(degrees) / np.linalg.norm(axis)))
        return pivot + rotation.apply(coords - pivot)

    ring = turn(points, cb, cg - cb, chi2)
    return turn(ring, cb, cb - ca, chi1)


def ring_error_terms(matched, target):
    """Partition ring-only fixed-frame mean square error after matching χ."""
    centroid = matched.mean(axis=0) - target.mean(axis=0)
    m = matched - matched.mean(axis=0)
    t = target - target.mean(axis=0)
    u, _, vt = np.linalg.svd(m.T @ t)
    proper = np.eye(3)
    proper[-1,-1] = np.linalg.det(u @ vt)
    residual = m @ (u @ proper @ vt) - t
    shape = np.sum(residual**2)/len(t)
    centered = np.sum((m-t)**2)/len(t)
    if shape > centered+1e-12:
        raise ValueError("proper rigid fit increased ring error")
    return dict(centroid_mse=float(centroid @ centroid), shape_mse=float(shape),
                orientation_mse=float(max(0.,centered-shape)))


def attachment_replay(model, native, split_bond=False):
    """Transport a rigid ring between local frames, without fitting ring atoms."""
    names = ("CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2")
    ring = np.array([model[n] for n in names])
    target = np.array([native[n] for n in names])

    def frame(points, a, b, c):
        x = points[c] - points[b]
        x = x / np.linalg.norm(x)
        z = np.cross(points[b] - points[a], x)
        z = z / np.linalg.norm(z)
        basis = np.stack((x, np.cross(z, x), z))
        if not np.isclose(np.linalg.det(basis), 1., atol=1e-12, rtol=0):
            raise ValueError("unusable attachment frame")
        return basis

    def errors(coords):
        diff = coords - target
        return dict(ring_rmsd=float(np.sqrt(np.mean(np.sum(diff**2, axis=1)))),
                    centroid=float(np.linalg.norm(diff.mean(axis=0))))

    result = {"original": errors(ring)}
    for label, atoms in (("CB", ("N","CA","CB")), ("CG", ("CA","CB","CG"))):
        anchor = atoms[-1]
        local = (ring - model[anchor]) @ frame(model,*atoms).T
        moved = native[anchor] + local @ frame(native,*atoms)
        result[label] = errors(moved)
        if split_bond and label=="CB":
            # CG is the first ring atom. Both vectors are now in the same
            # deposited CB frame, with χ1 already matched.
            vector = moved[0] - native["CB"]
            desired = native["CG"] - native["CB"]
            length = np.linalg.norm(vector)
            desired_length = np.linalg.norm(desired)
            direction, desired_direction = vector/length, desired/desired_length
            cross = np.cross(direction, desired_direction)
            sine = np.linalg.norm(cross)
            cosine = np.dot(direction, desired_direction)
            if sine<1e-12 and cosine<0:
                raise ValueError("ambiguous antiparallel attachment axes")
            angle = np.arctan2(sine,cosine)
            rv = angle*cross/sine if sine>1e-12 else np.zeros(3)
            turned = native["CB"] + Rotation.from_rotvec(rv).apply(moved-native["CB"])
            change = desired_length-length
            result["length_only"] = errors(moved + change*direction)
            result["bend_only"] = errors(turned)
            combined = turned + change*desired_direction
            result["length_change"] = float(change)
            result["bend_degrees"] = float(np.degrees(angle))
        if split_bond and label=="CG" and not np.allclose(moved,combined,atol=1e-8,rtol=0):
            raise ValueError("bond length and bend did not reproduce CG-frame transfer")
    return result


def measure_seed(directory, state, fixed, reference, ring_partition, attachments=False, split_bond=False):
    def raw(label):
        row = load(directory, state["pool_sha256"], label)
        return {o.identity: o.position for o in observations(row["raw"])}

    zero = raw("chi1-+0.json")
    if zero.keys() != reference.keys():
        raise ValueError("unexpected atom mask")
    ids = sorted(zero)
    points = np.array([zero[i] for i in ids])
    target = np.array([reference[i] for i in ids])
    start = fixed | {i.name: np.array(zero[i]) for i in ids}
    native = fixed | {i.name: reference[i] for i in ids}
    angles = torsions(native)
    delta = [math.remainder(a-b, 360) for a,b in zip(angles, torsions(start))]

    def at(a,b):
        return rotated(points, start["CA"], start["CB"], start["CG"], a, b)

    def rms(coords):
        return float(np.sqrt(np.sum((coords-target)**2)/len(ids)))

    eligible = []
    for label in state["eligible"]:
        match = re.fullmatch(r"chi1-([+-]\d+)(?:-ring([+-]\d+))?\.json", label)
        if match is None:
            raise ValueError("unexpected offset")
        generated = raw(label)
        replay = at(int(match[1]), int(match[2] or 0))
        if generated.keys()!=zero.keys() or not np.allclose(
            replay, [generated[i] for i in ids], atol=1e-8, rtol=0
        ):
            raise ValueError(f"{directory}/{label}: independent rotation replay failed")
        eligible.append(rms(replay))
    matched = at(*delta)
    measured = torsions(fixed | {i.name: xyz for i,xyz in zip(ids, matched)})
    if any(abs(math.remainder(a-b, 360))>1e-8 for a,b in zip(angles, measured)):
        raise ValueError("deposited torsion mismatch")
    result = dict(delta=delta, eligible=len(eligible), grid=min(eligible),
                  clipped=rms(at(*np.clip(delta,-15,15))), matched=rms(matched))
    if ring_partition:
        ring = [i for i,atom in enumerate(ids) if atom.name!="CB"]
        if len(ring)!=9:
            raise ValueError("expected nine indole atoms")
        terms = ring_error_terms(matched[ring],target[ring])
        if not math.isclose(sum(terms.values()),np.sum((matched[ring]-target[ring])**2)/9,abs_tol=1e-12):
            raise ValueError("ring mean square error decomposition failed")
        result["ring"] = terms
    if attachments or split_bond:
        model = fixed | {i.name: xyz for i,xyz in zip(ids,matched)}
        result["attachments"] = attachment_replay(model,{n:np.asarray(p) for n,p in native.items()},split_bond)
    return result


def run(output,ring_partition=False,attachments=False,split_bond=False):
    evidence = OwnedRun(output)
    evidence.write("source.json", dict(panels=PANELS))
    results = {}
    for folder,pin in PANELS.items():
        parent = ROOT/folder
        snapshot = load(parent,pin,"snapshot.json")
        for key,state in load(parent,pin,"decisions.json").items():
            case = folder+"/"+key
            if not state.get("selected"):
                results[case] = dict(unscored=state.get("error",state.get("excluded","no selection")))
                continue
            if "sources" in snapshot:
                group,name = key.split("/")
                source = load(ROOT/group,snapshot["sources"][group],"snapshot.json")
                site = source["sites"][name] if "sites" in source else source["ledger"][name]["site"]
            else:
                site = snapshot["ledger"][key]["site"]
            cell = prepare_cell(site,dict(parent="TRP",state="TRP"),MASKS["TRP"].split("-"),None)
            fixed = {o.identity.name: np.array(o.position) for o in cell.request.observations
                     if o.identity.component in cell.request.targets}
            reference = {o.identity:o.position for o in extract_reference(cell)}
            results[case] = {role:measure_seed(parent/(key.replace("/","_")+"-"+role),state[role],
                                               fixed,reference,ring_partition,attachments,split_bond) for role in state["seeds"]}
    evidence.write("diagnostic.json",results)
    evidence.write("complete.json",dict(members=dict(evidence.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--ring-partition",action="store_true")
    parser.add_argument("--attachments",action="store_true")
    parser.add_argument("--split-bond",action="store_true")
    run(**vars(parser.parse_args()))
