"""Private single-site controls: graph-labelled tetrahedral H, fixed heavy atoms.

Run from the repository root with a fresh tmp/dec22-aliphatic* folder and Probe 2.18.
Each residue type starts independently from the original shared-heavy structure.
"""

import csv
import gzip
import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np

from dvbfixer.chemical_reconstruction.measurement import angle_degrees
from dvbfixer.ffutils.dat import DatRecord
from scripts.chemical_reconstruction_geometry_comparison import audit, authority, topology
from scripts.pilot_arg_probe import audit as probe_audit
from scripts.pilot_arg_probe import severe
from scripts.probe_grid_strict import inventory, sha, xyz
from scripts.probe_public_branch_panel import key
from scripts.trial_amide_h import validate
from scripts.trial_arg_combined import GRID, GRID_SHA, checked

TYPES = ("ALA", "VAL", "LEU", "ILE", "MET")


def graph_data(res, site):
    if res not in TYPES:
        raise ValueError("outside aliphatic pilot")
    graph = authority(res, res, *site).state.graph
    ideal = {a.name: np.array(a.ideal_position) for a in graph.atoms}
    heavy = {a.name for a in graph.atoms if a.element != "H"}
    adj = {n: set() for n in ideal}
    for b in graph.bonds:
        adj[b.atom1].add(b.atom2)
        adj[b.atom2].add(b.atom1)
    groups = {
        c: sorted(adj[c] - heavy)
        for c in sorted(heavy - {"CA"})
        if c.startswith("C") and adj[c] - heavy
    }
    return ideal, heavy, adj, groups


def unit(v):
    norm = np.linalg.norm(v)
    if not np.isfinite(norm) or norm < 1e-6:
        raise ValueError("degenerate frame")
    return v / norm


def frame(p, c, a, b):
    x = unit(p[a] - p[c])
    z = unit(np.cross(x, p[b] - p[c]))
    return np.array([x, np.cross(z, x), z])


def place(res, site, heavy_atoms):
    ideal, heavy, adj, groups = graph_data(res, site)
    p = {n: np.asarray(v, float) for n, v in heavy_atoms.items()}
    if p.keys() != heavy or any(v.shape != (3,) or not np.isfinite(v).all() for v in p.values()):
        raise ValueError("expected only complete finite heavy coordinates")
    points = {}
    for c, hs in groups.items():
        others = sorted(adj[c] & heavy)
        u = [unit(p[a] - p[c]) for a in others]
        if len(adj[c]) != 4:
            raise ValueError("non-tetrahedral carbon")
        if len(hs) == 1:
            directions = [-unit(sum(u))]
        elif len(hs) == 2:
            # Retain the graph's prochiral assignment relative to both heavy bonds.
            normal = unit(np.cross(*u))
            z = frame(ideal, c, *others)[2]
            signs = [np.sign(z @ (ideal[h] - ideal[c])) for h in hs]
            if signs[0] * signs[1] != -1:
                raise ValueError("ambiguous methylene")
            directions = [
                -unit(sum(u)) / math.sqrt(3) + s * math.sqrt(2 / 3) * normal for s in signs
            ]
        else:
            # Transport the graph methyl phase around the single heavy bond.
            (a,) = others
            b = min((adj[a] & heavy) - {c})
            rotation = frame(ideal, c, a, b).T @ frame(p, c, a, b)
            directions = [unit(ideal[h] - ideal[c]) @ rotation for h in hs]
        for h, d in zip(hs, directions, strict=True):
            points[h] = p[c] + 1.09 * d
    return points


def rewrite(raw, record, res, site):
    rows = {k[-1]: l for k, l in inventory(raw).items() if k[:3] == site}
    ideal, heavy, _, groups = graph_data(res, site)
    if rows.keys() != ideal.keys() or any(
        l[16:20] != b" " + res.encode() or float(l[54:60]) != 1 or l[76:78].strip() != n[0].encode()
        for n, l in rows.items()
    ):
        raise ValueError("inventory, altloc, element or occupancy")
    owned = [
        a
        for a in record.added_atoms
        if tuple(a[k].strip() for k in ("chain", "resid", "icode")) == site
    ]
    for hs in groups.values():
        for h in hs:
            hits = [a for a in owned if a["atom"].strip() == h]
            if len(hits) != 1 or hits[0]["element"] != "H" or hits[0]["resname"] != res:
                raise ValueError(f"{h} lacks unique .dat ownership")
    points = place(res, site, {n: xyz(rows[n]) for n in heavy})
    for h, point in points.items():
        fields = "".join(f"{x:8.3f}" for x in point).encode()
        if len(fields) != 24:
            raise ValueError("PDB overflow")
        line = rows[h]
        raw = raw.replace(line, line[:30] + fields + line[54:], 1)
    return raw


def measure(path, site, res, probe, out):
    p = validate(path, site, res)
    ideal, heavy, adj, groups = graph_data(res, site)
    lengths, angles, wrong = [], [], []
    for c, hs in groups.items():
        for h in hs:
            lengths.append(abs(math.dist(p[c], p[h]) - 1.09))
            angles.extend(abs(angle_degrees(p[h], p[c], p[n]) - 109.471) for n in adj[c] - {h})
        if len(hs) > 1:
            a, *rest = sorted(adj[c] & heavy)
            b = rest[0] if rest else min((adj[a] & heavy) - {c})
            if len(hs) == 2:
                for h in hs:
                    if np.prod([frame(q, c, a, b)[2] @ (q[h] - q[c]) for q in (ideal, p)]) <= 0:
                        wrong.append(h)
            else:
                # Check named cyclic order, allowing an arbitrary methyl rotation.
                signs = [np.linalg.det([q[h] - q[c] for h in hs]) for q in (ideal, p)]
                if signs[0] * signs[1] <= 0:
                    wrong.extend(hs)
    names = {h for hs in groups.values() for h in hs}
    contacts = []
    issues = audit(str(path), res, res, site, {h: p[h] for h in names}, contact_details=contacts)
    pairs = sorted({tuple(sorted((x["target"], x["partner"]))) for x in contacts})
    probe_audit(probe, path, dict(site=site, names=list(groups)), out)
    atoms = inventory(out.with_suffix(".pdb").read_bytes())
    with gzip.open(out.with_suffix(".txt.gz"), "rt") as f:
        all_pairs = severe(f.read(), {k: l.decode() for k, l in atoms.items()})
    mask = {(*site, h) for h in names}
    local = sorted(pair for pair in all_pairs if mask.intersection(pair))
    return dict(
        bond_err_A=max(lengths),
        angle_err_deg=max(angles),
        geometry_ok=max(lengths) <= 0.02 and max(angles) <= 10,
        names_ok=not wrong,
        wrong_names=";".join(wrong),
        issues=";".join(issues),
        clashes=len(pairs),
        pairs=json.dumps(pairs),
        probe_clashes=len(local),
        probe_pairs=json.dumps(local),
    )


def run(case, res, folder, probe, row):
    source = Path(case["input"])
    masked = inventory(checked(source, case["source_sha"]))
    path = source.parent / "shared-heavy/prepared.pdb"
    if json.loads((path.parent / "execution.json").read_bytes())["rc"]:
        raise ValueError("failed preparation")
    raw = path.read_bytes()
    dat = path.with_suffix(".dat")
    record = DatRecord.load(dat)
    row.update(prepared_sha=sha(raw), dat_sha=sha(dat.read_bytes()))
    atoms = inventory(raw)
    sites = dict.fromkeys(k[:3] for k, l in atoms.items() if l[17:20] == res.encode())
    skipped = []
    for site in sites:
        try:
            _, heavy, _, groups = graph_data(res, site)
            moved = {(*site, h) for hs in groups.values() for h in hs}
            if moved & masked.keys():
                raise ValueError("observed H")
            for n in heavy:
                k = (*site, n)
                if (
                    k in record.added_keys()
                    or masked[k][16:20] != b" " + res.encode()
                    or float(masked[k][54:60]) != 1
                    or xyz(masked[k]) != xyz(atoms[k])
                ):
                    raise ValueError("missing or changed heavy atom")
            validate(path, site, res)
            result = rewrite(raw, record, res, site)
            break
        except (ValueError, KeyError) as exc:
            skipped.append((site, str(exc)))
    row["skipped"] = json.dumps(skipped)
    if len(skipped) == len(sites):
        raise ValueError("no eligible site" if sites else "absent")
    row.update(chain=site[0], resid=site[1], icode=site[2], hydrogens=len(moved))
    folder.mkdir()
    after = folder / "trial.pdb"
    after.write_bytes(result)

    def blank(data):
        return b"".join(
            l[:30] + b" " * 24 + l[54:] if l.startswith(b"ATOM  ") and key(l) in moved else l
            for l in data.splitlines(True)
        )

    row.update(
        trial_sha=sha(result),
        fixed=blank(raw) == blank(after.read_bytes()),
        repeat=result == rewrite(raw, record, res, site) == rewrite(blank(raw), record, res, site),
    )
    if not row["fixed"] or not row["repeat"]:
        raise ValueError("fixed bytes or blind repeat")
    for phase, pdb in (("before", path), ("after", after)):
        stats = measure(pdb, site, res, probe, folder / phase)
        row.update({f"{phase}_{k}": v for k, v in stats.items()})
    row["failure"] = ";".join(
        [k for k in ("names_ok", "geometry_ok") if not stats[k]]
        + [k for k in ("issues", "probe_clashes") if stats[k]]
    )


def main(root, probe):
    if subprocess.check_output([probe, "-version"], text=True).strip() != "probe.2.18.211005":
        raise ValueError("expected Probe 2.18")
    cases = [d["case"] for d in json.loads(checked(GRID, GRID_SHA)).values()]
    root.mkdir()
    rows = []
    for case in cases:
        for res in TYPES:
            row = dict(case=case["label"], res=res, source_sha=case["source_sha"])
            rows.append(row)
            try:
                run(case, res, root / (case["label"] + "-" + res), probe, row)
            except (ValueError, KeyError, OSError, subprocess.CalledProcessError) as exc:
                row["failure"] = f"{type(exc).__name__}: {exc}"
        topology.cache_clear()
    with (root / "results.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=dict.fromkeys(k for row in rows for k in row))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main(Path(sys.argv[1]), sys.argv[2])
