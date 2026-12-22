"""Private frozen methyl trial. Run from repository root with Probe 2.18 path."""

import csv
import io
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist
from scipy.spatial.transform import Rotation

from dvbfixer.diagnose.geometry import VDW_RADII_ANGSTROM as RADII
from dvbfixer.ffutils.dat import DatRecord
from scripts import dec22_aliphatic as base

ROOT = Path("tmp/dec22-methyl-01")
CONTROL = Path("tmp/dec22-aliphatic-01")
PLAN = "655d4ca8ffaea2f2f651ba92b557880cbd75a1cedef95a1842c15c977ea6b83f"
CSV_SHA = "8fd7fad2c05eed917bb14319c834313b341fac48a4ba1df9a3b87a38cd43be08"
GRID = np.arange(-45, 46, 3)


def rotations(center, neighbor, points):
    axis = base.unit(center - neighbor)
    angles = np.radians(GRID)[:, None, None]
    v = points - center
    return (
        center
        + v * np.cos(angles)
        + np.cross(axis, v) * np.sin(angles)
        + ((v @ axis)[:, None] * axis * (1 - np.cos(angles)))
    )


def excluded(h, adj):
    seen = {h}
    for _ in range(3):
        seen |= {b for a in seen for b in adj[a]}
    return seen


def overlap(d, radii):
    return np.maximum(0, RADII["H"] + radii - d) ** 2


def select(groups, coords, elements, adj):
    """One or two methyls. Factor the exact joint score into fixed and cross terms."""
    moving = {h for _, _, hs in groups for h in hs}
    fixed = sorted(coords.keys() - moving)
    context = np.array([coords[k] for k in fixed])
    radii = np.array([RADII[elements[k]] for k in fixed])
    shape = (len(GRID),) * len(groups)
    score = np.zeros(shape)
    choices = []
    for i, (c, a, hs) in enumerate(groups):
        pts = rotations(np.array(coords[c]), np.array(coords[a]), np.array([coords[h] for h in hs]))
        choices.append(pts)
        cost = 0.04 * (GRID / 30) ** 2
        for j, h in enumerate(hs):
            skip = excluded(h, adj)
            keep = np.array([k not in skip for k in fixed])
            cost += overlap(cdist(pts[:, j], context[keep]), radii[keep]).sum(axis=1)
        score += cost.reshape((-1,) + (1,) * (len(groups) - 1 - i))
    if len(groups) == 2:
        for j, h in enumerate(groups[0][2]):
            skip = excluded(h, adj)
            for k, other in enumerate(groups[1][2]):
                if other not in skip:
                    score += overlap(cdist(choices[0][:, j], choices[1][:, k]), RADII["H"])
    if len(groups) not in (1, 2) or not np.isfinite(score).all():
        raise ValueError("invalid methyl score")
    best = min(np.ndindex(shape), key=lambda idx: (score[idx], sum(GRID[i] ** 2 for i in idx), idx))
    phases = {g[0][-1]: int(GRID[i]) for g, i in zip(groups, best, strict=True)}
    points = {
        h: choices[i][best[i], j] for i, (_, _, hs) in enumerate(groups) for j, h in enumerate(hs)
    }
    return points, dict(
        phases=phases, zero=float(score[(len(GRID) // 2,) * len(groups)]), score=float(score[best])
    )


def build(raw, groups, top):
    coords, elements, adj = top
    points, info = select(groups, coords, elements, adj)
    rows = base.inventory(raw)
    result = raw
    for h, p in points.items():
        line = rows[h]
        fields = "".join(f"{x:8.3f}" for x in p).encode()
        if len(fields) != 24:
            raise ValueError("PDB overflow")
        result = result.replace(line, line[:30] + fields + line[54:], 1)
    reread = base.inventory(result)
    restored = result
    for c, a, hs in groups:
        origin = np.array(coords[c])
        axis = base.unit(origin - coords[a])
        rot = Rotation.from_rotvec(axis * np.radians(info["phases"][c[-1]]))
        for h in hs:
            expected = origin + rot.apply(np.array(coords[h]) - origin)
            if not np.allclose(expected, base.xyz(reread[h]), rtol=0, atol=0.000501):
                raise ValueError("named rotation mismatch")
            l = reread[h]
            restored = restored.replace(l, l[:30] + rows[h][30:54] + l[54:], 1)
    if restored != raw:
        raise ValueError("fixed bytes changed")
    return result, info


def prepare(row, case, folder):
    site = tuple(row[k] for k in ("chain", "resid", "icode"))
    res = row["res"]
    source = Path(case["input"]).parent / "shared-heavy/prepared.pdb"
    original = base.checked(source, row["prepared_sha"])
    dat = source.with_suffix(".dat")
    base.checked(dat, row["dat_sha"])
    path = CONTROL / folder.name / "trial.pdb"
    raw = base.checked(path, row["trial_sha"])
    # The original pilot checks unique .dat ownership for every side-chain H.
    if base.rewrite(original, DatRecord.load(dat), res, site) != raw:
        raise ValueError("analytical baseline mismatch")
    base.validate(path, site, res)
    _, heavy, adj, groups = base.graph_data(res, site)
    methyl = []
    for c, hs in groups.items():
        if len(hs) == 3:
            (a,) = adj[c] & heavy
            methyl.append(((*site, c), (*site, a), [(*site, h) for h in hs]))
    top = base.topology(str(path))
    result, info = build(raw, methyl, top)
    again, repeat = build(raw, methyl, top)
    if result != again or repeat != info:
        raise ValueError("nonrepeatable")
    folder.mkdir()
    (folder / "optimized.pdb").write_bytes(result)
    return dict(
        **info, optimized_sha=base.sha(result), repeat=True, fixed=True, named_rotation=True
    )


def passed(stats):
    return (
        str(stats["geometry_ok"]) == "True"
        and str(stats["names_ok"]) == "True"
        and not stats["issues"]
        and int(stats["probe_clashes"]) == 0
        and int(stats["clashes"]) == 0
    )


def compare(row, stats):
    row.update({f"optimized_{k}": v for k, v in stats.items()})
    row["optimized_pass"] = passed(stats)
    for label, prefix in (("original", "before_"), ("analytical", "after_")):
        control = {k.removeprefix(prefix): v for k, v in row.items() if k.startswith(prefix)}
        ok = passed(control)
        row[label + "_pass"] = ok
        row[label + "_change"] = ("gain" if not ok else "loss") if ok != passed(stats) else "same"
        for metric in ("clashes", "probe_clashes"):
            row[label + "_delta_" + metric] = stats[metric] - int(control[metric])
    row["failure"] = ";".join(
        [k for k in ("geometry_ok", "names_ok") if not stats[k]]
        + [k for k in ("issues", "probe_clashes") if stats[k]]
    )


def main(probe):
    base.checked(ROOT / "protocol.txt", PLAN)
    cases = {
        e["case"]["label"]: e["case"]
        for e in json.loads(base.checked(base.GRID, base.GRID_SHA)).values()
    }
    rows = list(
        csv.DictReader(io.StringIO(base.checked(CONTROL / "results.csv", CSV_SHA).decode()))
    )
    selections = {}
    for row in rows:
        name = row["case"] + "-" + row["res"]
        row["analytical_failure"] = row["failure"]
        if not row["trial_sha"]:
            selections[name] = dict(failure=row["failure"])
            continue
        try:
            selections[name] = prepare(row, cases[row["case"]], ROOT / name)
        except (ValueError, KeyError, OSError) as exc:
            selections[name] = dict(failure=f"{type(exc).__name__}: {exc}")
        finally:
            base.topology.cache_clear()
    with (ROOT / "choices.json").open("x") as f:
        json.dump(selections, f, indent=2, allow_nan=False)
    if subprocess.check_output([probe, "-version"], text=True).strip() != "probe.2.18.211005":
        raise ValueError("expected Probe 2.18")
    for row in rows:
        folder = ROOT / (row["case"] + "-" + row["res"])
        row.update(selections[folder.name])
        if not row.get("optimized_sha"):
            continue
        row["phases"] = json.dumps(row["phases"])
        site = tuple(row[k] for k in ("chain", "resid", "icode"))
        path = folder / "optimized.pdb"
        try:
            base.checked(path, row["optimized_sha"])
            compare(row, base.measure(path, site, row["res"], probe, folder / "probe"))
        except (ValueError, KeyError, OSError, subprocess.CalledProcessError) as exc:
            row["failure"] = f"{type(exc).__name__}: {exc}"
        finally:
            base.topology.cache_clear()
    with (ROOT / "results.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=dict.fromkeys(k for row in rows for k in row))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main(sys.argv[1])
