"""Private post-processing experiment on the frozen Dec 21 repeat panel (angstrom)."""

import csv
import itertools
import json
import math
import shutil
import sys
from pathlib import Path

import numpy as np

from dvbfixer.chemical_reconstruction.measurement import angle_degrees
from scripts.chemical_reconstruction_geometry_comparison import audit, topology
from scripts.probe_grid_strict import inventory
from scripts.probe_h_repeat_dec21 import differences, digest, inspect_run
from scripts.probe_public_branch_panel import xyz

ROOT = Path("tmp/h-repeat-dec21")
SITES = {"2LYZ-A68": ("A", "68", ""), "2LYZ-A114": ("A", "114", ""), "1A32-A4": ("A", "4", "")}
# Signs for Hx2 relative to upstream x downstream, following the project's ARG ideal.
CH2 = {"CB": ("CA", "CG", 1), "CG": ("CB", "CD", 1), "CD": ("CG", "NE", -1)}
PARENTS = {
    "CB": ("HB2", "HB3"),
    "CG": ("HG2", "HG3"),
    "CD": ("HD2", "HD3"),
    "NE": ("HE",),
    "NH1": ("HH11", "HH12"),
    "NH2": ("HH21", "HH22"),
}
HEAVY = {"CA", *PARENTS, "CZ"}
NAMES = set(itertools.chain.from_iterable(PARENTS.values()))


def unit(v):
    length = np.linalg.norm(v)
    if not np.isfinite(length) or length < 1e-6:
        raise ValueError("degenerate ARG frame")
    return v / length


def place(heavy, state):
    """Only the eight defining heavy positions and canonical +1 state are admitted."""
    if state != "ARG" or heavy.keys() != HEAVY:
        raise ValueError("expected canonical guanidinium ARG heavy frame")
    p = {n: np.asarray(v, dtype=float) for n, v in heavy.items()}
    if any(v.shape != (3,) or not np.isfinite(v).all() for v in p.values()):
        raise ValueError("invalid point")
    result = {}
    for center, (a, b, sign) in CH2.items():
        u, v = (unit(p[n] - p[center]) for n in (a, b))
        axis = -unit(u + v) / math.sqrt(3)
        normal = sign * math.sqrt(2 / 3) * unit(np.cross(u, v))
        for name, direction in zip(PARENTS[center], (axis + normal, axis - normal), strict=True):
            result[name] = p[center] + 1.09 * direction
    u, v = (unit(p[n] - p["NE"]) for n in ("CD", "CZ"))
    unit(np.cross(u, v))
    result["HE"] = p["NE"] - 1.01 * unit(u + v)
    # Each terminal N uses the NE-CZ-N plane. HH12 and HH21 face NE.
    for n, sign in (("NH1", -1), ("NH2", 1)):
        axis = unit(p[n] - p["CZ"])
        ref = unit(p["NE"] - p["CZ"])
        transverse = sign * math.sqrt(3) / 2 * unit(ref - axis * (ref @ axis))
        for name, offset in zip(PARENTS[n], (transverse, -transverse), strict=True):
            result[name] = p[n] + 1.01 * (axis / 2 + offset)
    return result


def rewrite(data, site):
    rows = {k[-1]: line for k, line in inventory(data).items() if k[:3] == site}
    if (
        {l[17:20] for l in rows.values()} != {b"ARG"}
        or any(l[16:17] != b" " or l[76:78].strip().decode() != n[0] for n, l in rows.items())
        or rows.keys() != HEAVY | NAMES | {"N", "C", "O", "H", "HA"}
    ):
        raise ValueError("expected complete internal ARG")
    points = place({n: xyz(rows[n]) for n in HEAVY}, "ARG")
    for name, point in points.items():
        fields = "".join(f"{x:8.3f}" for x in point).encode()
        if len(fields) != 24:
            raise ValueError("PDB overflow")
        line = rows[name]
        data = data.replace(line, line[:30] + fields + line[54:], 1)
    return data


def geometry(path, site):
    coords, _, graph = topology(str(path))
    p = {k[-1]: np.array(v) for k, v in coords.items() if k[:3] == site}
    lengths, angles, planes = [], [], []
    for n, names in PARENTS.items():
        carbon = n in CH2
        neighbors = {k[-1] for k in graph[*site, n]}
        expected = CH2[n][:2] if carbon else (("CD", "CZ") if n == "NE" else ("CZ",))
        if neighbors != set(expected) | set(names):
            raise ValueError("parent topology")
        for h in names:
            if graph[*site, h] != {(*site, n)}:
                raise ValueError("H topology")
            lengths.append(abs(math.dist(p[h], p[n]) - (1.09 if carbon else 1.01)))
            for other in neighbors - {h}:
                angles.append(
                    abs(angle_degrees(p[h], p[n], p[other]) - (109.471 if carbon else 120))
                )
            if not carbon:
                a, b = ("CD", "CZ") if n == "NE" else ("NE", "CZ")
                normal = unit(np.cross(p[a] - p[n], p[b] - p[n]))
                planes.append(abs(normal @ (p[h] - p[n])))
    contacts = []
    issues = audit(
        str(path), "ARG", "ARG", site, {n: p[n] for n in NAMES}, contact_details=contacts
    )
    # The audit visits an intra-proposal H-H clash in both directions.
    contacts = sorted(
        (
            c
            for c in contacts
            if c["partner"][:3] != site
            or c["partner"][-1] not in NAMES
            or c["target"] < c["partner"]
        ),
        key=lambda c: (c["target"], c["partner"]),
    )
    return dict(
        bond_error_A=max(lengths),
        angle_error_deg=max(angles),
        plane_A=max(planes),
        geometry=int(max(lengths) < 0.02 and max(angles) < 10 and max(planes) < 0.02),
        clashes=len(contacts),
        issues=";".join(issues),
    ), contacts


def run_one(case, tag, out):
    site = SITES[case]
    source = ROOT / case / tag
    folder = out / case / tag
    folder.mkdir(parents=True)
    old = source / "prepared.pdb"
    new = folder / old.name
    saved = json.loads((source / "audit.json").read_text())
    if digest(old) != saved["pdb"] or digest(old.with_suffix(".dat")) != saved["dat"]:
        raise ValueError("saved result drift")
    for name in ("input.pdb", "input.dat", "prepared.dat"):
        shutil.copyfile(source / name, folder / name)
    control = case == "1A32-A4"
    raw = old.read_bytes()
    new.write_bytes(raw if control else rewrite(raw, site))
    after = new.read_bytes()
    keys = set() if control else {(*site, n) for n in NAMES}

    def masked(data):
        for k, line in inventory(data).items():
            if k in keys:
                data = data.replace(line, line[:30] + b" " * 24 + line[54:], 1)
        return data

    if masked(raw) != masked(after) or topology(str(old))[1:] != topology(str(new))[1:]:
        raise ValueError("collateral change")
    details, _, local = inspect_run(folder)
    checks = details["checks"]
    if details["dat"] != saved["dat"] or not all(
        v for k, v in checks.items() if k not in {"geometry", "global_h"}
    ):
        raise ValueError(checks)
    row = dict(
        case=case,
        run=tag,
        other_bytes=1,
        topology=1,
        dat=1,
        heavy_local_before=int(saved["checks"]["geometry"]),
        heavy_local_after=int(checks["geometry"]),
        target_h_failures=sum(tuple(f["atom"][:3]) == site for f in details["h_failures"]),
        global_before=int(saved["checks"]["global_h"]),
        global_after=int(checks["global_h"]),
        global_failures=len(details["h_failures"]),
    )
    before = {
        k: xyz(v) for k, v in inventory(raw).items() if k[:3] == site and v[76:78].strip() == b"H"
    }
    row["changed"] = differences(before, local)["changed"]
    if not control:
        for label, path in (("before", old), ("after", new)):
            metrics, contacts = geometry(path, site)
            row.update({f"{label}_{k}": v for k, v in metrics.items()})
            details[label + "_H_contacts"] = contacts
    (folder / "audit.json").write_text(json.dumps(details, indent=2))
    return row, (before, local)


def main(out):
    out.mkdir()
    runs, pairs = [], []
    for case in SITES:
        group = {}
        for mode, i in itertools.product(("ordinary", "fixed"), range(1, 4)):
            tag = mode + str(i)
            row, group[tag] = run_one(case, tag, out)
            runs.append(row)
        for a, b in itertools.combinations(group, 2):
            pair = dict(case=case, a=a, b=b)
            for label, x, y in zip(("before", "after"), group[a], group[b], strict=True):
                for scope in ("residue", "side"):
                    if scope == "side" and case == "1A32-A4":
                        continue
                    sets = [
                        {k: v for k, v in d.items() if scope == "residue" or k[-1] in NAMES}
                        for d in (x, y)
                    ]
                    diff = differences(*sets)
                    pair.update({f"{label}_{scope}_{k}": v for k, v in diff.items()})
            pairs.append(pair)
    for name, rows in (("runs", runs), ("pairs", pairs)):
        with (out / f"{name}.csv").open("x", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0])
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
