"""Private ARG after-CB local fit on a staged, ownership-checked proposal.

The caller supplies six generated heavy atoms, never a complete parent.
No environment templates, charge assignment, system construction or H preparation.
Publication and independent geometry/crystal checks belong to the panel driver.
"""

import math

import numpy as np
from scipy.optimize import minimize
from scipy.spatial.distance import cdist
from scipy.spatial.transform import Rotation

from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
from dvbfixer.diagnose.geometry import VDW_RADII_ANGSTROM as RADII
from dvbfixer.protein_completion.links import parse_declared_links
from scripts.chemical_reconstruction_geometry_comparison import authority
from scripts.pilot_arg_h import HEAVY, PARENTS, place, unit
from scripts.probe_arg_coverage import NAMES

H = [h for group in PARENTS.values() for h in group]
MOVING = NAMES + H
AXIS = ["CA", "CB", "CG", "CD", "NE"]
METALS = {"MG", "CA", "ZN", "FE", "NA", "K"}
LIMIT = np.deg2rad([25] * 4 + [3] * 3 + [6] * 3)
WEIGHT = np.array([1 / np.deg2rad(40) ** 2] * 4 + [0.08] * 6)


def identity(a):
    return a.chain_id, a.sequence_number, a.insertion_code


def validate_links(lines, atoms, site):
    serials = {a.serial: a for a in atoms}
    for link in parse_declared_links(lines, atoms):
        if any(identity(ref.component) == site for ref in (link.left, link.right)):
            raise ValueError("target LINK requires chemistry")
    for line in lines:
        if not line.startswith("CONECT"):
            continue
        fields = [line[i : i + 5].strip() for i in range(6, len(line.rstrip()), 5)]
        if len(fields) < 2 or not all(f.isdigit() and int(f) in serials for f in fields):
            raise ValueError("dangling or malformed CONECT")
        if any(identity(serials[int(f)]) == site for f in fields):
            raise ValueError("target CONECT requires chemistry")


def environment(data, site):
    lines, atoms = _parse_source(data)
    if any(a.alternate_location for a in atoms):
        raise ValueError("select altloc before fitting")
    if len({(identity(a), a.name) for a in atoms}) != len(atoms):
        raise ValueError("ambiguous atom")
    validate_links(lines, atoms, site)
    target = {a.name: a for a in atoms if identity(a) == site}
    if target.keys() != HEAVY | {"N", "C", "O"} or any(
        a.residue_name != "ARG"
        or a.record != "ATOM  "
        or a.element != n[0]
        or float(lines[a.line_index][54:60]) != 1
        for n, a in target.items()
    ):
        raise ValueError("expected full occupancy heavy ARG")
    frame = {n: np.asarray(target[n].position) for n in HEAVY}
    # CB to any generated H is below 9 A for the admitted side chain.
    fixed = [
        a
        for a in atoms
        if not (identity(a) == site and a.name in NAMES)
        and math.dist(frame["CB"], a.position) <= 10 + 2 * max(RADII.values())
    ]
    if any(a.element not in RADII for a in fixed):
        raise ValueError("unknown local element radius")
    # Do not silently model a possible coordination site as a repulsive contact.
    if any(a.element in METALS and math.dist(frame["CB"], a.position) < 10 for a in fixed):
        raise ValueError("nearby metal requires coordination evidence")
    graph = authority("ARG", "ARG", *site).state.graph
    adj = {a.name: set() for a in graph.atoms}
    for b in graph.bonds:
        adj[b.atom1].add(b.atom2)
        adj[b.atom2].add(b.atom1)
    if any(not 0.9 < math.dist(frame[a], frame[b]) < 1.8 for a in HEAVY for b in adj[a] & HEAVY):
        raise ValueError("invalid staged chain")
    # The nearest external peptide atom is four bonds from CG and HB.
    # With no extra target links all exclusions are internal.
    r = np.array([1.0 if n.startswith(("HE", "HH")) else RADII[n[0]] for n in MOVING])
    sizes = np.r_[r, [RADII[a.element] for a in fixed]]
    cuts = np.triu(r[:, None] + sizes[None, :], 1)
    for i, n in enumerate(MOVING):
        near = {n}
        for _ in range(3):
            near |= {b for a in near for b in adj[a]}
        for j, m in enumerate(MOVING):
            if m in near:
                cuts[i, j] = 0
        for j, a in enumerate(fixed, len(MOVING)):
            if identity(a) == site and a.name in near:
                cuts[i, j] = 0
            elif a.element == "O" and (
                a.residue_name == "HOH"
                or (a.record == "ATOM  " and a.name == "O" and a.residue_name in STANDARD)
            ):
                if n.startswith(("HE", "HH")):
                    cuts[i, j] = 1.85
                elif n.startswith("N"):
                    cuts[i, j] = 2.90
    return frame, cuts, np.array([a.position for a in fixed]), lines, target


STANDARD = set(
    "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split()
)


def kinematics(frame):
    """Rotations around moving axes. Each derivative is axis × final lever arm."""
    initial = frame | place(frame, "ARG")
    names = MOVING + ["CA", "CB"]
    start = np.array([initial[n] for n in names])
    groups = []
    for i in range(4):
        downstream = set(AXIS[i + 2 :] + ["CZ", "NH1", "NH2"])
        hs = [h for n, g in PARENTS.items() if n in downstream | {AXIS[i + 1]} for h in g]
        groups.append([j for j, n in enumerate(MOVING) if n in downstream or n in hs])
    groups.extend([[names.index(h) for h in group] for group in PARENTS.values()])
    starts = [names.index(n) for n in AXIS[:4]]
    ends = [names.index(n) for n in AXIS[1:]]
    centers = [names.index(n) for n in PARENTS]

    def transform(x):
        p = start.copy()
        axes, origins = [], []
        for i, (a, b) in enumerate(zip(starts, ends, strict=True)):
            axis = unit(p[b] - p[a])
            axes.append(axis)
            origins.append(p[b])
            g = groups[i]
            p[g] = p[b] + Rotation.from_rotvec(axis * x[i]).apply(p[g] - p[b])
        axes.extend(axes[:3])
        for n, a in (("NE", "CD"), ("NH1", "NE"), ("NH2", "NE")):
            c = p[names.index(n)]
            axes.append(unit(np.cross(p[names.index(a)] - c, p[names.index("CZ")] - c)))
        origins.extend(p[centers])
        for i in range(4, 10):
            g = groups[i]
            p[g] = origins[i] + Rotation.from_rotvec(axes[i] * x[i]).apply(p[g] - origins[i])
        return p[: len(MOVING)], np.asarray(axes), np.asarray(origins)

    incidence = np.zeros((10, len(MOVING)))
    for i, g in enumerate(groups):
        incidence[i, g] = 1
    return transform, incidence


def objective(frame, cuts, fixed):
    transform, incidence = kinematics(frame)

    def score(p, x):
        all_points = np.vstack((p, fixed))
        distances = cdist(p, all_points)
        i, j = np.nonzero(distances < cuts)
        d = distances[i, j]
        if np.any(d < 1e-10):
            raise ValueError("coincident nonbonded pair")
        overlap = cuts[i, j] - d
        excess = np.maximum(0, overlap - 0.30)
        value = overlap @ overlap + 8 * (excess @ excess) + WEIGHT @ (x * x)
        grad = np.zeros_like(p)
        g = ((-2 * overlap - 16 * excess) / d)[:, None] * (p[i] - all_points[j])
        np.add.at(grad, i, g)
        internal = j < len(p)
        np.add.at(grad, j[internal], -g[internal])
        return float(value), grad

    def fun(x):
        p, axes, origins = transform(x)
        value, grad = score(p, x)
        torque = incidence @ np.cross(p, grad) - np.cross(origins, incidence @ grad)
        return value, np.sum(torque * axes, axis=1) + 2 * WEIGHT * x

    return transform, score, fun


def optimize(data: bytes, site: tuple[str, str, str]):
    frame, cuts, fixed, lines, target = environment(data, site)
    transform, score, fun = objective(frame, cuts, fixed)
    zero = np.zeros(10)
    before = fun(zero)[0]
    result = minimize(
        fun,
        zero,
        jac=True,
        method="L-BFGS-B",
        bounds=list(zip(-LIMIT, LIMIT, strict=True)),
        options={"ftol": 1e-12, "gtol": 1e-7, "maxls": 50},
    )
    p = transform(result.x)[0].round(3)
    after = score(p, result.x)[0]
    issues = []
    if not result.success or not np.isfinite(p).all():
        issues.append("solver")
    if not after <= before:
        issues.append("worse")
    coords = dict(zip(MOVING, p.tolist(), strict=True))
    for n in NAMES:
        idx = target[n].line_index
        field = "".join(f"{v:8.3f}" for v in coords[n])
        if len(field) != 24:
            raise ValueError("coordinate overflow")
        lines[idx] = lines[idx][:30] + field + lines[idx][54:]
    hs = {n: coords[n] for n in H}
    candidate = {n: coords[n] for n in NAMES}
    ref = place(frame | candidate, "ARG")
    shift = max(math.dist(hs[n], ref[n].round(3)) for n in H)
    if shift > 0.11:
        issues.append("H shift")
    return dict(
        candidate=candidate,
        hydrogens=hs,
        before=before,
        after=after,
        issues=issues,
        output="".join(lines).encode(),
        degrees=np.rad2deg(result.x).tolist(),
        iterations=result.nit,
        shift_A=shift,
        solver=result.message,
        neighbors=len(fixed),
    )
