"""Replay frozen candidates and regularize only failed, generated heavy atoms."""
import argparse
import json
import math
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from scripts.chemical_reconstruction_file_controls import atom_key, compose, inventory
from scripts.chemical_reconstruction_geometry_comparison import audit, authority, topology

from dvbfixer.chemical_reconstruction.contracts import ConstraintKind, Observation, Unit
from dvbfixer.chemical_reconstruction.measurement import angle_degrees, ordered_stereo_volume
from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
from dvbfixer.diagnose.chemistry import _PEPTIDE_ANGLE_RANGES
from dvbfixer.diagnose.geometry import VDW_RADII_ANGSTROM


def regularize(fixed, elements, adjacency, name, state, site, start, *, angle_guard=False,
               fixed_hydroxyl=None):
    mobile = [(*site, n) for n in sorted(start)]
    new = set(mobile)
    if not new or fixed.keys() & new:
        raise ValueError("fixed and generated ownership must be disjoint")
    points = fixed | {k: start[k[-1]] for k in mobile}
    keys = mobile + sorted(fixed)
    index = {k: i for i, k in enumerate(keys)}
    xyz = np.array([points[k] for k in keys], dtype=float)
    initial = xyz[:len(mobile)].copy()
    auth = authority(name, state, *site)
    graph = auth.state.graph
    ideal = {a.name: a.ideal_position for a in graph.atoms if a.element not in {"H", "D"}}
    neighbours = {n: set() for n in ideal}
    bonds, angles, contacts, planes, stereo, amides = [], [], [], [], [], []
    for b in graph.bonds:
        if b.atom1 not in ideal or b.atom2 not in ideal:
            continue
        neighbours[b.atom1].add(b.atom2)
        neighbours[b.atom2].add(b.atom1)
        pair = [(*site, n) for n in (b.atom1, b.atom2)]
        if new.intersection(pair):
            bonds.append((*map(index.get, pair), b.ideal_length))
    for center, others in neighbours.items():
        for a, b in combinations(sorted(others), 2):
            names = (a, center, b)
            triple = [(*site, n) for n in names]
            if new.intersection(triple):
                angles.append((*map(index.get, triple), angle_degrees(*(ideal[n] for n in names))))
    if fixed_hydroxyl:
        oxygen, hydrogen = fixed_hydroxyl
        h, o, cb = ((*site, n) for n in (hydrogen, oxygen, "CB"))
        if h not in fixed or o not in new or h not in adjacency[o]:
            raise ValueError("fixed hydroxyl H is not bound to the generated oxygen")
        # CCD hydroxyl geometry includes the named H even on this heavy-only
        # route. The endpoint stays an observation, never an optimizer variable.
        reference = {a.name: a.ideal_position for a in graph.atoms}
        bonds.append((index[h], index[o], math.dist(reference[hydrogen], reference[oxygen])))
        angles.append((index[cb], index[o], index[h],
                       angle_degrees(reference["CB"], reference[oxygen], reference[hydrogen])))
    for con in auth.constraints(minimum_volume=.05, planar_tolerance_angstrom=.05):
        indices = [index[(*site, a.name)] for a in con.atoms]
        if min(indices) >= len(mobile):
            continue
        if con.kind == ConstraintKind.PLANARITY:
            planes.append(indices)
        else:
            stereo.append((con, indices))
    for atom in mobile:
        excluded = {atom}
        for _ in range(3):
            excluded |= {b for a in excluded for b in adjacency[a]}
        for other in sorted(points.keys()-excluded):
            if other in new and other < atom:
                continue
            limit = VDW_RADII_ANGSTROM[elements[atom]]+VDW_RADII_ANGSTROM[elements[other]]-.65
            if math.dist(points[atom], points[other]) < limit+7:
                contacts.append((index[atom], index[other], limit))
    for n in ("N", "C", "SG"):
        k = (*site, n)
        for other in adjacency.get(k, ()):
            if other[:3] == site:
                continue
            if n == other[-1] == "SG" and k in new:
                bonds.append((index[k], index[other], 2.05))
            if {n, other[-1]} != {"C", "N"}:
                continue
            c, nitrogen = (k, other) if n == "C" else (other, k)
            atoms = {"C": c, "+N": nitrogen, "CA": (*c[:3], "CA"), "O": (*c[:3], "O"),
                     "+CA": (*nitrogen[:3], "CA")}
            if new.intersection((c, nitrogen)):
                bonds.append((index[c], index[nitrogen], 1.33))
            for names, (lo, hi) in _PEPTIDE_ANGLE_RANGES.items():
                triple = [atoms[label] for label in names]
                if new.intersection(triple):
                    angles.append((*map(index.get, triple), (lo+hi)/2))
            plane = [atoms[label] for label in ("CA", "C", "+N", "+CA")]
            if new.intersection(plane):
                amides.append([index[a] for a in plane])

    def arrays(terms, columns):
        table = np.array(terms, dtype=float).reshape(-1, columns+1)
        return (*table[:, :columns].astype(int).T, table[:, -1])

    bi, bj, lengths = arrays(bonds, 2)
    ai, aj, ak, degrees = arrays(angles, 3)
    ci, cj, limits = arrays(contacts, 2)
    cosines = np.cos(np.radians(degrees))

    def residual(flat):
        xyz[:len(mobile)] = flat.reshape(-1, 3)
        left, right = xyz[ai]-xyz[aj], xyz[ak]-xyz[aj]
        cosine = np.sum(left*right, axis=1)/np.maximum(1e-12, np.linalg.norm(left, axis=1)*np.linalg.norm(right, axis=1))
        parts = [(np.linalg.norm(xyz[bi]-xyz[bj], axis=1)-lengths)/.035,
                 (cosine-cosines)/.075, np.maximum(0, limits-np.linalg.norm(xyz[ci]-xyz[cj], axis=1))/.12,
                 (flat-initial.ravel())*.15]
        if angle_guard:
            # A small mean error can hide one failing valence angle. Use a
            # hinge inside the audit envelope, leaving acceptable angles free.
            actual = np.degrees(np.arccos(np.clip(cosine, -1, 1)))
            parts.append(np.maximum(0., np.abs(actual-degrees)-10.) / .25)
        for indices in planes+amides:
            a, b, c, *rest = xyz[indices]
            normal = np.cross(b-a, c-a)
            parts.append((np.array(rest)-a) @ normal / max(1e-12, np.linalg.norm(normal))/.025)
        for con, indices in stereo:
            signed = con.orientation*ordered_stereo_volume(con.kind, tuple(xyz[indices]))
            parts.append([max(0., .45-signed)/.06])
        return np.concatenate(parts)

    x = initial.ravel()
    solved = least_squares(residual, x, bounds=(x-2, x+2), max_nfev=250)
    if not solved.success or not np.isfinite(solved.x).all():
        raise ValueError("local geometry minimization did not converge")
    return {k[-1]: tuple(p) for k, p in zip(mobile, solved.x.reshape(-1, 3), strict=True)}


def rescue(path, name, state, site, candidates, fixed):
    _, elements, adj = topology(path)
    evidence = []
    for refine in (False, True):
        for method, start in candidates:
            if start is None:
                continue
            try:
                pts = regularize(fixed, elements, adj, name, state, site, start) if refine else start
                rounded = {n: tuple(round(x, 3) for x in p) for n, p in pts.items()}
                issues = audit(path, name, state, site, pts, fixed_context=fixed)
                if refine:
                    issues = sorted(set(issues) | set(audit(path, name, state, site, rounded, fixed_context=fixed)))
            except ValueError as exc:
                issues = [str(exc)]
            evidence.append(dict(method=method, refined=refine, issues=issues))
            if not issues:
                return dict(positions=rounded, attempts=evidence)
    remaining = set(elements)-fixed.keys()
    if len(remaining) == 1:
        from scripts.chemical_reconstruction_singleton_lattice import search_singleton

        target, = remaining
        if target[:3] != site:
            raise ValueError("singleton outside target site")
        pts, details = search_singleton(path, name, state, site, target[-1], fixed)
        evidence.append(dict(method="singleton-lattice", issues=[] if pts else [details["status"]], **details))
        return dict(positions=pts, attempts=evidence)
    return dict(positions=None, attempts=evidence)


def run(root, output):
    output.mkdir(exist_ok=False)
    for panel in ("01", "1TIM"):
        inputs = root/f"sidechain-only-recheck-{panel}"
        models = json.loads((inputs/"results.json").read_text())
        fixers = json.loads((root/f"pdbfixer-recheck-{panel}/scores.json").read_text())
        results = []
        for m, f in zip(models, fixers, strict=True):
            if (m["residue"], m["label"]) != (f["residue"], f["label"]):
                raise ValueError("paired row mismatch")
            site = ("A", m["number"], "")
            coords, _, _ = topology(m["path"])
            mask = {(*site, n) for n in m["mask"]}
            fixed = {k: v for k, v in coords.items() if k not in mask}
            candidates = [("prototype", m.get("positions")), ("pdbfixer", f.get("positions"))]
            if any(set(p) != set(m["mask"]) for _, p in candidates if p is not None):
                raise ValueError("candidate mask mismatch")
            result = rescue(m["path"], m["residue"], m["state"], site, candidates, fixed)
            results.append(dict(residue=m["residue"], label=m["label"], **result))
        (output/f"{panel}.json").write_text(json.dumps(results, indent=2))
    run_natural(root, output/"5J13")


def run_natural(root, directory):
    directory.mkdir(exist_ok=False)
    original = (root/"5J13-protein-H-rebuild-01/input.pdb").read_bytes()
    initial = str(root/"boundary-5J13-01/heavy-stage/checkpoint/output.pdb")
    other = str(root/"pdbfixer-recheck-01/5J13-output.pdb")
    primary, elements, _ = topology(initial)
    alternate, _, _ = topology(other)
    _, atoms = _parse_source(original)
    _, repaired_atoms = _parse_source(Path(initial).read_bytes())
    refs = {(a.chain_id, a.sequence_number, a.insertion_code, a.name): atom_key(a) for a in repaired_atoms}
    fixed_keys = {(a.chain_id, a.sequence_number, a.insertion_code, a.name) for a in atoms}
    masks = inventory(original)
    owned = {(r.chain_id, r.sequence_number, r.insertion_code, n) for (r, _), names in masks.items() for n in names}
    if owned & fixed_keys or set(refs) != fixed_keys | owned:
        raise ValueError("5J13 candidate ownership mismatch")
    current = primary.copy()
    reports = []
    for (r, name), names in masks.items():
        site = (r.chain_id, r.sequence_number, r.insertion_code)
        picks = [(*site, n) for n in names]
        candidates = [(m, {k[-1]: points[k] for k in picks}) for m, points in
                      (("prototype", primary), ("pdbfixer", alternate))]
        # Audit in the initial checkpoint, then verify every site again in
        # the composed structure (an earlier site may now have a new neighbour).
        result = rescue(initial, name, name, site, candidates, {k: v for k, v in current.items() if k not in picks})
        reports.append(dict(site=site, name=name, **result))
        if result["positions"] is not None:
            current.update({(*site, n): p for n, p in result["positions"].items()})
    (directory/"proposals.json").write_text(json.dumps(reports, indent=2))
    if any(r["positions"] is None for r in reports):
        raise ValueError("5J13 geometry refusal")
    additions = [Observation(refs[k], elements[k], current[k], Unit.ANGSTROM) for k in sorted(owned)]

    def validate(path):
        final, _, _ = topology(str(path))
        for row in reports:
            site = tuple(row["site"])
            points = {n: final[*site, n] for n in row["positions"]}
            findings = audit(str(path), row["name"], row["name"], site, points)
            if findings:
                raise ValueError(f"{site}: composed geometry failed: {findings}")

    compose(directory, original, additions, description="5J13 geometry-only heavy repair", validate_pdb=validate)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    run(**vars(parser.parse_args()))
