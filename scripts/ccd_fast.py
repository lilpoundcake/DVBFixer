"""Private in-memory ARG after-CB control. No cross-mask structure cache."""

import itertools
import math
from io import StringIO
from types import FunctionType

import numpy as np

from scripts import chemical_reconstruction_geometry_comparison as geometry
from scripts import light_arg_seed as baseline
from scripts.light_arg_seed import light, panel
from scripts.probe_crystal_colony import insert_atoms


def _bind(fn, **dependencies):
    """Run frozen Python code with local dependencies; never patch module globals."""
    if not dependencies.keys() <= set(fn.__code__.co_names):
        raise ValueError("unexpected frozen dependencies")
    local = FunctionType(
        fn.__code__, fn.__globals__ | dependencies, fn.__name__, fn.__defaults__, fn.__closure__
    )
    local.__kwdefaults__ = fn.__kwdefaults__
    return local


def _grid(frame, cuts, fixed, target):
    phase = baseline.angles(frame | {"N": target["N"].position})
    transform, score, _ = light.objective(frame, cuts, fixed)
    grid = []
    for i, chi in enumerate(itertools.product((-60, 60, 180), repeat=4)):
        p = transform(np.r_[np.deg2rad(chi - phase), np.zeros(6)])[0]
        pose = dict(zip(light.NAMES, p[:6].round(3).tolist(), strict=True))
        grid.append((score(p, np.zeros(10))[0], i, chi, pose))
    return sorted(grid)[:5]


def search(source, site):
    baseline.validate_frame(source)
    lines, atoms = light._parse_source(source)
    group = [a for a in atoms if light.identity(a) == site]

    def stage(pose):
        if list(pose) != light.NAMES:
            raise ValueError("unexpected ARG atom order")
        return insert_atoms(lines, atoms, group, pose)

    seed = stage(baseline.seed(source, site))
    frame, cuts, fixed, template, target = light.environment(seed, site)
    mask = {(*site, n) for n in light.NAMES}
    # OpenMM disulfide inference depends on SG positions, never on the six
    # moving ARG atoms. The audit overlays all six with the current candidate.
    topology = geometry.topology.__wrapped__(StringIO(seed.decode("ascii")))
    if not mask <= topology[0].keys():
        raise ValueError("missing ARG topology")
    audit = _bind(geometry.audit, topology=lambda _: topology)
    graph = light.authority("ARG", "ARG", *site).state.graph
    bonds = [
        (b.atom1, b.atom2) for b in graph.bonds if b.atom1 in light.HEAVY and b.atom2 in light.HEAVY
    ]

    def verify(data, pose=None):
        inventory = panel.inventory(data)
        actual = {n: panel.xyz(inventory[*site, n]) for n in light.NAMES}
        if data != stage(actual) or (pose is not None and data != stage(pose)):
            raise ValueError("staged pose mismatch")
        return actual

    def environment(data, requested):
        if requested != site:
            raise ValueError("site changed")
        pose = verify(data)
        current = template.copy()
        moving = {}
        for n in light.NAMES:
            i = target[n].line_index
            row = current[i]
            fields = "".join(f"{v:8.3f}" for v in pose[n])
            if len(fields) != 24:
                raise ValueError("coordinate overflow")
            current[i] = row[:30] + fields + row[54:]
            moving[n] = np.asarray(pose[n])
        if "".join(current).encode() != data:
            raise ValueError("non-coordinate change")
        updated = frame | moving
        if any(not 0.9 < math.dist(updated[a], updated[b]) < 1.8 for a, b in bonds):
            raise ValueError("invalid staged chain")
        return updated, cuts, fixed, current, target

    optimize = _bind(light.optimize, environment=environment)
    attempts = []
    for value, i, chi, pose in _grid(frame, cuts, fixed, target):
        data = stage(pose)
        fit = optimize(data, site)
        output = fit.pop("output")
        candidate = fit["candidate"]
        verify(output, candidate)
        issues = fit["issues"]
        issues.extend(audit(None, "ARG", "ARG", site, candidate))
        plane = panel.offset(candidate)
        if plane > 0.4:
            issues.append("plane")
        gap = panel.image_gap(source, output, mask)
        if not gap > 0:
            issues.append("images")
        if not issues:
            fit["score"] = 0.0 - 4 * fit["after"]
        attempts.append(
            dict(
                index=str(i),
                chi=chi,
                initial_overlap=value,
                radial=0.0,
                **fit,
                plane_A=plane,
                gap_A="inf" if math.isinf(gap) else gap,
                start_sha=panel.sha(data),
                output_sha=panel.sha(output),
            )
        )
    best = min((a for a in attempts if not a["issues"]), key=lambda a: a["after"], default=None)
    output = stage(best["candidate"]) if best else None
    if best and panel.sha(output) != best["output_sha"]:
        raise ValueError("winner serialization changed")
    return attempts, best, output
