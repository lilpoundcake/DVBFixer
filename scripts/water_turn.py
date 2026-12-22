"""Private post-analytical rigid water trial. See tmp/water-turn-01/protocol.txt."""

import gzip
import itertools
import json
import math
from pathlib import Path

import gemmi
import numpy as np
from scipy.spatial.distance import cdist, pdist
from scipy.spatial.transform import Rotation

from dvbfixer.chemical_reconstruction.measurement import angle_degrees
from dvbfixer.diagnose.geometry import VDW_RADII_ANGSTROM as R
from dvbfixer.ffutils.dat import DatRecord
from scripts import pilot_arg_probe, pilot_h_audit
from scripts.chemical_reconstruction_geometry_comparison import topology
from scripts.cis_trial import outcomes
from scripts.dec22_audit import edges, expanded
from scripts.dec22_refine import PROBE
from scripts.joint_arg_relax import admitted, render
from scripts.probe_grid_strict import hydrogen_bonds, image_gap, inventory, sha, xyz
from scripts.probe_h_ranked_rotamers import baseline_readback
from scripts.trial_arg_combined import checked
from scripts.trial_summary import read
from scripts.trial_transfer import write


def valid(p):
    a, b = np.linalg.norm(p[1:] - p[0], axis=1)
    return 0.90 <= a <= 1.05 and 0.90 <= b <= 1.05 and 99 <= angle_degrees(p[1], p[0], p[2]) <= 110


def rigid(p, q):
    return (
        np.array_equal(p[0], q[0])
        and valid(p)
        and valid(q)
        and np.max(abs(pdist(p) - pdist(q))) <= 0.002
        and abs(angle_degrees(p[1], p[0], p[2]) - angle_degrees(q[1], q[0], q[2])) <= 0.2
    )


def choose(p, context, cut):
    i = np.arange(256)
    z = 1 - (2 * i + 1) / 256
    r = np.sqrt(1 - z * z)
    phi = math.pi * (3 - math.sqrt(5)) * i
    axes = np.column_stack((r * np.cos(phi), r * np.sin(phi), z))
    vectors = np.deg2rad(np.arange(5, 181, 5))[:, None, None] * axes
    matrices = Rotation.from_rotvec(vectors.reshape(-1, 3)).as_matrix()
    pairs = np.round(p[0] + (p[1:] - p[0]) @ matrices.transpose(0, 2, 1), 3)
    gap = cdist(pairs.reshape(-1, 3), context) - cut
    ok = np.flatnonzero(gap.reshape(len(pairs), -1).min(axis=1) > 0.10)
    score = np.sum((pairs[ok] - p[1:]) ** 2, axis=(1, 2))
    for j in ok[np.argsort(score, kind="stable")]:
        q = np.vstack((p[0], pairs[j]))
        if rigid(p, q):
            return q
    return None


def nearby(source, coords, elements, water):
    """Include explicit H in images. Bound moving H copies by their O sphere."""
    (header,) = [l for l in source.splitlines() if l.startswith(b"CRYST1")]
    cell = gemmi.UnitCell(
        *(
            float(header[a:b])
            for a, b in ((6, 15), (15, 24), (24, 33), (33, 40), (40, 47), (47, 54))
        )
    )
    group = gemmi.SpaceGroup(header[55:66].decode().strip())
    orth = np.array(cell.orth.mat.tolist())
    frac = np.linalg.inv(orth)
    keys = sorted(coords.keys() - set(water[1:]))
    center = coords[water[0]]
    points = np.array([coords[k] for k in keys])
    sizes = np.array([R[elements[k]] for k in keys])
    idx = keys.index(water[0])
    radius = 3 + max(R.values())
    reach = np.linalg.norm(frac, axis=1) * radius
    for op in group.operations():
        delta = (
            points @ frac.T @ (np.array(op.rot) / op.DEN).T
            + np.array(op.tran) / op.DEN
            - frac @ center
        )
        bounds = [
            range(math.ceil(-r - x.max()), math.floor(r - x.min()) + 1)
            for r, x in zip(reach, delta.T, strict=True)
        ]
        for shift in itertools.product(*bounds):
            image = (delta + shift) @ orth.T
            keep = np.linalg.norm(image, axis=1) <= radius
            if op.triplet() == "x,y,z" and shift == (0, 0, 0):
                keep[idx] = False
            elif keep[idx]:
                raise ValueError("nearby symmetry copy of mobile water")
            for j in np.flatnonzero(keep):
                yield (keys[j], op.triplet(), shift), image[j] + center, sizes[j] + R["H"] - 0.9


def donor_contacts(p, labels, points, elements):
    return {
        (i, label)
        for i, h in enumerate(p[1:])
        for label, a in zip(labels, points, strict=True)
        if elements[label[0]] in {"N", "O"}
        and 2.5 <= math.dist(p[0], a) <= 3.4
        and 1.4 <= math.dist(h, a) <= 2.6
        and angle_degrees(p[0], h, a) >= 120
    }


def eligible(water, atoms, observed, owned, graph):
    o, *hs = water
    return (
        o in observed
        and o not in owned
        and observed[o][17:20] == b"HOH"
        and observed[o][76:78].strip() == b"O"
        and observed[o][16:17] == b" "
        and xyz(observed[o]) == xyz(atoms[o])
        and {k for k in atoms if k[:3] == o[:3]} == set(water)
        and graph[o] == set(hs)
        and all(graph[h] == {o} for h in hs)
        and set(hs) <= owned
        and not set(hs).intersection(observed)
        and all(
            atoms[k][16:20] == b" HOH" and atoms[k][76:78].strip() == e
            for k, e in zip(water, (b"O", b"H", b"H"), strict=True)
        )
    )


def turn(path, source, target):
    raw = path.read_bytes()
    record = DatRecord.load(path.with_suffix(".dat"))
    admitted(raw, source, target, record)
    atoms = inventory(raw)
    _, elements, graph = topology(str(path))
    coords = {k: xyz(v) for k, v in atoms.items()}
    mask = [(*target["site"], n) for n in target["names"]]
    sites = {
        k[:3]
        for k, line in atoms.items()
        if line[17:20] == b"HOH"
        and elements[k] == "H"
        and any(math.dist(coords[k], coords[j]) <= R["H"] + R[elements[j]] - 0.9 for j in mask)
    }
    if len(sites) != 1:
        return raw, {"status": "multiple" if sites else "clean"}
    (site,) = sites
    water = [(*site, n) for n in ("O", "H1", "H2")]
    if not set(water) <= atoms.keys() or not eligible(
        water, atoms, inventory(source), record.added_keys(), graph
    ):
        return raw, {"status": "ineligible"}
    p = np.array([coords[k] for k in water])
    if not valid(p):
        return raw, {"status": "distorted"}
    labels, points, cut = zip(*nearby(source, coords, elements, water), strict=True)
    q = choose(p, points, cut)
    if q is None:
        return raw, {"status": "blocked"}
    result = render(raw, dict(zip(water[1:], q[1:], strict=True)))
    after = inventory(result)
    if any(after[k] != line for k, line in atoms.items() if k not in water[1:]):
        raise ValueError("unauthorized edit")
    q = np.array([xyz(after[k]) for k in water])
    old, new = (donor_contacts(v, labels, points, elements) for v in (p, q))
    gaps = [cdist(v[1:], points) - cut for v in (p, q)]
    if not rigid(p, q) or gaps[1].min() <= 0.10:
        raise ValueError("invalid roundtrip")
    return result, dict(
        status="turned",
        water=":".join(site).rstrip(":"),
        gap0=round(float(gaps[0].min()), 4),
        gap1=round(float(gaps[1].min()), 4),
        nearest=round(float(cdist(q[1:], points).min()), 4),
        lost=len(old - new),
        gained=len(new - old),
    )


def pairs(prefix):
    atoms = {k: v.decode() for k, v in inventory(prefix.with_suffix(".pdb").read_bytes()).items()}
    with gzip.open(prefix.with_suffix(".txt.gz"), "rt") as stream:
        return pilot_arg_probe.severe(stream.read(), atoms)


def evaluate(path, source, target, r, prefix, changed):
    site = tuple(target["site"])
    checks = baseline_readback(path, source, target)
    checks["hydrogen_bonds"] = hydrogen_bonds(*topology(str(path)))
    checks["images"] = (
        image_gap(source, path.read_bytes(), {(*site, n) for n in target["names"]}) > 0
    )
    local = r["after_local"]
    if changed:
        old = prefix
        prefix = path.parent / "probe"
        local = pilot_arg_probe.audit(PROBE, path, target, prefix)["local"]
        if pairs(prefix) != pairs(old):
            raise ValueError("Probe drift")
    return dict(
        after_failed=";".join(k for k, v in checks.items() if not v),
        after_site=str(int(pilot_h_audit.audit(path, site)["site_pass"])),
        after_wide=str(expanded(prefix, site, local)),
    )


def run_one(base, out, case, r):
    source = checked(case["input"], r["source_sha"])
    (target,) = case["targets"]
    path = base / "analytical" / r["pdb_sha"] / "prepared.pdb"
    raw = checked(path, r["after_sha"])
    dat = checked(path.with_suffix(".dat"), r["dat_sha"])
    result, info = turn(path, source, target)
    if turn(path, source, target) != (result, info):
        raise ValueError("repeat drift")
    if edges(case["input"], inventory(source)) != edges(path, inventory(source)):
        raise ValueError("observed graph drift")
    prefix = path.parent / "probe"
    before = evaluate(path, source, target, r, prefix, False)
    if any(r[k] != v for k, v in before.items()):
        raise ValueError((r["case"], before))
    after = before
    if result != raw:
        out.mkdir(parents=True)
        dest = out / "prepared.pdb"
        dest.write_bytes(result)
        dest.with_suffix(".dat").write_bytes(dat)
        checked(dest.with_suffix(".dat"), r["dat_sha"])
        if (
            topology(str(path))[1:] != topology(str(dest))[1:]
            or turn(dest, source, target)[0] != result
        ):
            raise ValueError("graph or idempotence drift")
        after = evaluate(dest, source, target, r, prefix, True)
        if (set(after["after_failed"].split(";")) - {""}) - set(
            before["after_failed"].split(";")
        ) or after["after_site"] < before["after_site"]:
            raise ValueError("audit regression")
    row = dict(case=r["case"], **info)
    for i, metrics in enumerate((before, after)):
        row.update({f"{k}{i}": v for k, v in outcomes(r | metrics, True).items()})
    return row, dict(
        source=r["source_sha"], before=r["after_sha"], after=sha(result), dat=r["dat_sha"]
    )


def main(root):
    rows, evidence = [], {}
    sources = None
    for arm, archive in (("bonus", "contact"), ("final", "trial")):
        base = Path(f"tmp/cis-{archive}-01")
        panels = json.loads((base / "grid.json").read_bytes())
        records = [r for r in read(base / "readback.csv") if r["method"] == "cis"]
        ids = {r["source_sha"] for r in records}
        if (
            len(records) != 34
            or len(ids) != 34
            or ids != panels.keys()
            or sources not in (None, ids)
        ):
            raise ValueError("cohort drift")
        sources = ids
        for r in records:
            case = panels[r["source_sha"]]["case"]
            if case["label"] != r["case"] or r["index"] != "cis":
                raise ValueError("wrong selection")
            row, proof = run_one(base, root / arm / r["case"], case, r)
            rows.append(dict(arm=arm, **row))
            evidence[arm + ":" + r["case"]] = proof
            topology.cache_clear()
        subset = [row for row in rows if row["arm"] == arm]
        print(
            arm,
            {
                k: sum(row[k] for row in subset)
                for k in subset[0]
                if k.startswith(("broad", "quality", "sym_hit", "exact_hit"))
            },
            flush=True,
        )
    write(root / "paired.csv", rows)
    (root / "hashes.json").write_text(json.dumps(evidence, indent=2))


if __name__ == "__main__":
    main(Path("tmp/water-turn-01"))
