"""Private from-mask control. No saved poses, fitted ranking weights or prepared H."""

import itertools
import json
import sys
from pathlib import Path

import numpy as np

from dvbfixer.chemical_reconstruction.measurement import torsion_degrees
from scripts import joint_arg_fit as joint
from scripts import light_arg as light
from scripts import light_arg_panel as panel
from scripts.probe_crystal_colony import staged_bytes
from scripts.trial_transfer import validate_frame, write

RULE = """Six reused X-ray masks. Orient ideal CCD ARG by N/CA/CB, anchored
at observed CB, enumerate 81 absolute chi1..4 combinations (-60,60,180).
Rank by local steric objective with analytical H, zero deviation penalty.
Refine first five using light_arg; lowest accepted final objective, stable
ties, no fallback. Same independent geometry and heavy image checks. Freeze
all before any reference readback. Count failures. No prepared inputs."""


def axes(points):
    x = light.unit(points["CB"] - points["CA"])
    z = light.unit(np.cross(x, points["N"] - points["CA"]))
    return np.array([x, np.cross(z, x), z])


def seed(source, site):
    atoms = panel.inventory(source)
    observed = {k[-1]: np.array(panel.xyz(v)) for k, v in atoms.items() if k[:3] == site}
    if observed.keys() != {"N", "CA", "C", "O", "CB"}:
        raise ValueError("not a masked internal ARG")
    graph = light.authority("ARG", "ARG", *site).state.graph
    ideal = {a.name: np.array(a.ideal_position) for a in graph.atoms}
    rot = axes(ideal).T @ axes(observed)
    return {
        n: ((ideal[n] - ideal["CB"]) @ rot + observed["CB"]).round(3).tolist() for n in light.NAMES
    }


def angles(points):
    order = ["N", *light.AXIS, "CZ"]
    return np.array([torsion_degrees(tuple(points[n] for n in order[i : i + 4])) for i in range(4)])


def search(source, site, folder):
    """Include input validation, template placement, grid, refinement and heavy audit."""
    validate_frame(source)
    folder.mkdir()
    target = dict(res="ARG", site=list(site), names=light.NAMES)
    case = dict(targets=[target], source_sha=panel.sha(source))
    data = staged_bytes(case, source, seed(source, site))
    frame, cuts, fixed, _, target_atoms = light.environment(data, site)
    phase = angles(frame | {"N": target_atoms["N"].position})
    transform, score, _ = light.objective(frame, cuts, fixed)
    grid = []
    for i, chi in enumerate(itertools.product((-60, 60, 180), repeat=4)):
        p = transform(np.r_[np.deg2rad(chi - phase), np.zeros(6)])[0]
        pose = dict(zip(light.NAMES, p[:6].round(3).tolist(), strict=True))
        value = score(p, np.zeros(10))[0]
        grid.append((value, i, chi, pose))
    attempts = []
    for value, i, chi, pose in sorted(grid)[:5]:
        path = folder / f"{i}.pdb"
        path.write_bytes(staged_bytes(case, source, pose))
        start = dict(index=str(i), chi=chi, initial_overlap=value, radial=0.0)
        attempts.append(panel.step(case, source, start, path))
    best = min((a for a in attempts if not a["issues"]), key=lambda a: a["after"], default=None)
    output = staged_bytes(case, source, best["candidate"]) if best else None
    if best and panel.sha(output) != best["output_sha"]:
        raise ValueError("winner serialization changed")
    return attempts, best, output


def freeze(root):
    root.mkdir()
    hashes = {
        str(p): panel.sha(p.read_bytes())
        for p in map(Path, [__file__, light.__file__, panel.__file__, joint.__file__])
    }
    joint.save(root / "rule.json", dict(rule=RULE, hashes=hashes, panel=str(root / "cache")))
    source_grid = json.loads(Path("tmp/exposure-run-01/grid.json").read_bytes())
    if len(source_grid) != 6:
        raise ValueError("unexpected six")
    picks, logs, grid = [], [], {}
    for d, entry in source_grid.items():
        case = entry["case"]
        (target,) = case["targets"]
        source = panel.checked(case["input"], d)
        if (
            case["source_sha"] != d
            or sorted(target["names"]) != light.NAMES
            or target["res"] != "ARG"
        ):
            raise ValueError("invalid case")
        attempts, best, output = search(source, tuple(target["site"]), root / d)
        i = best["index"] if best else ""
        if output:
            (root / d / "winner.pdb").write_bytes(output)
        row = dict(case=case["label"], source_sha=d, index=i, refusal="" if best else "all refused")
        logs.append(dict(row, panel="six", attempts=attempts))
        picks.append(row)
        grid[d] = dict(
            case=case,
            poses={i: best["candidate"]} if best else {},
            first=int(i) if i else None,
            spread=[],
        )
    joint.save(root / "trace.json", logs)
    joint.save(root / "grid.json", grid)
    write(root / "picks.csv", picks)
    joint.save(
        root / "freeze.json",
        {
            n: panel.sha((root / n).read_bytes())
            for n in ("rule.json", "grid.json", "trace.json", "picks.csv")
        },
    )


if __name__ == "__main__":
    mode, folder = sys.argv[1:]
    {"freeze": freeze, "replay": panel.replay}[mode](Path(folder))
