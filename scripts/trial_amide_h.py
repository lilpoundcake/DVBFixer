"""Private terminal NH2 trial. Run with a fresh output directory and Probe 2.18."""

import csv
import gzip
import json
import math
import subprocess
import sys
from itertools import combinations
from pathlib import Path

import numpy as np

from dvbfixer.chemical_reconstruction.measurement import angle_degrees
from dvbfixer.ffutils.dat import DatRecord
from scripts.chemical_reconstruction_geometry_comparison import audit, authority, topology
from scripts.pilot_arg_probe import audit as probe_audit
from scripts.pilot_arg_probe import severe
from scripts.pilot_arg_readback import PANELS
from scripts.pilot_h_audit import _check_links
from scripts.probe_grid_strict import inventory, sha, xyz
from scripts.probe_public_branch_panel import key

FRAME = {"GLN": ("CG", "CD", "OE1", "NE2"), "ASN": ("CB", "CG", "OD1", "ND2")}


def unit(v):
    length = np.linalg.norm(v)
    if not np.isfinite(length) or length < 1e-6:
        raise ValueError("degenerate amide frame")
    return v / length


def transverse(p, c, o, n):
    axis = unit(p[n] - p[c])
    return axis, unit(np.cross(np.cross(axis, p[o] - p[c]), axis))


def names(res, site):
    """Derive cis/trans from the declared ideal graph, including ASN's reversed suffix."""
    graph = authority(res, res, *site).state.graph
    ideal = {a.name: np.array(a.ideal_position) for a in graph.atoms}
    _, c, o, n = FRAME[res]
    _, side = transverse(ideal, c, o, n)
    bonded = {x for b in graph.bonds if n in (b.atom1, b.atom2) for x in (b.atom1, b.atom2)}
    hs = [a.name for a in graph.atoms if a.name in bonded and a.element == "H"]
    a, b = sorted(hs, key=lambda h: -(ideal[h] - ideal[n]) @ side)
    if not (ideal[a] - ideal[n]) @ side > 0 > (ideal[b] - ideal[n]) @ side:
        raise ValueError("ambiguous graph naming")
    return a, b


def place(res, site, heavy):
    """Nuclear distances in Å; no fitted H positions or reference target input."""
    _, c, o, n = FRAME[res]
    if heavy.keys() != {c, o, n}:
        raise ValueError("expected only amide C/O/N")
    p = {k: np.asarray(v, float) for k, v in heavy.items()}
    if any(v.shape != (3,) or not np.isfinite(v).all() for v in p.values()):
        raise ValueError("invalid point")
    axis, side = transverse(p, c, o, n)
    return {
        h: p[n] + 1.01 * (axis + sign * math.sqrt(3) * side) / 2
        for h, sign in zip(names(res, site), (1, -1), strict=True)
    }


def rewrite(raw, record, res, site):
    atoms = inventory(raw)
    rows = {k[-1]: line for k, line in atoms.items() if k[:3] == site}
    graph = authority(res, res, *site).state.graph
    if rows.keys() != {a.name for a in graph.atoms} or any(
        rows[a.name][16:20] != b" " + res.encode()
        or rows[a.name][76:78].strip().decode() != a.element
        or float(rows[a.name][54:60]) != 1
        for a in graph.atoms
    ):
        raise ValueError("inventory, occupancy, element or altloc")
    points = place(res, site, {a: xyz(rows[a]) for a in FRAME[res][1:]})
    for h, point in points.items():
        hits = [
            a
            for a in record.added_atoms
            if tuple(a[k].strip() for k in ("chain", "resid", "icode", "atom")) == (*site, h)
        ]
        if len(hits) != 1 or hits[0]["element"] != "H" or hits[0]["resname"] != res:
            raise ValueError(f"{h} lacks unique .dat ownership")
        fields = "".join(f"{x:8.3f}" for x in point).encode()
        if len(fields) != 24:
            raise ValueError("PDB overflow")
        line = rows[h]
        raw = raw.replace(line, line[:30] + fields + line[54:], 1)
    return raw


def validate(path, site, res):
    from collections import Counter

    raw = path.read_bytes()
    atoms = inventory(raw)
    coords, _, adj = topology(str(path))
    graph = authority(res, res, *site).state.graph
    rows = {k[-1]: line for k, line in atoms.items() if k[:3] == site}
    edges = {frozenset((b.atom1, b.atom2)) for b in graph.bonds}
    for a in graph.atoms:
        k = (*site, a.name)
        expected = {(*site, x) for e in edges if a.name in e for x in e if x != a.name}
        if a.name in {"N", "C"}:
            if len(adj[k] - expected) != 1:
                raise ValueError(f"terminal or noncanonical peptide at {a.name}")
            (flank,) = adj[k] - expected
            label = "-C" if a.name == "N" else "+N"
            if (
                flank[0] != site[0]
                or flank[-1] != label[1]
                or flank[:3] == site
                or not 1 <= math.dist(coords[k], coords[flank]) <= 1.7
            ):
                raise ValueError("not internal peptide")
            rows[label] = atoms[flank]
            expected.add(flank)
        if adj[k] != expected or not np.allclose(coords[k], xyz(rows[a.name]), rtol=0):
            raise ValueError("readback graph or coordinate mismatch")
    edges.update((frozenset(("-C", "N")), frozenset(("C", "+N"))))
    _check_links(raw.splitlines(), rows, Counter(l[6:11].strip() for l in atoms.values()), edges)
    return {a: np.array(xyz(line)) for a, line in rows.items()}


def geometry(res, site, p):
    _, c, o, n = FRAME[res]
    a, b = names(res, site)
    axis = unit(p[n] - p[c])
    normal = unit(np.cross(axis, p[o] - p[c]))
    signs = [np.cross(axis, p[h] - p[n]) @ normal for h in (a, b)]
    heavy = np.array([p[x] for x in FRAME[res]])
    center = heavy.mean(axis=0)
    plane = np.linalg.svd(heavy - center)[2][-1]
    angles = [angle_degrees(p[i], p[n], p[j]) for i, j in combinations((a, b, c), 2)]
    bond = max(abs(math.dist(p[n], p[h]) - 1.01) for h in (a, b))
    bend = max(abs(x - 120) for x in angles)
    offset = max(abs((p[h] - center) @ plane) for h in (a, b))
    deficit = abs(360 - sum(angles))
    return dict(
        names_ok=bool(signs[0] > 0 > signs[1]),
        bond_err_A=bond,
        angle_err_deg=bend,
        deficit_deg=deficit,
        CON_plane_A=max(abs((p[h] - p[n]) @ normal) for h in (a, b)),
        heavy_plane_A=max(abs((heavy - center) @ plane)),
        H_plane_A=offset,
        geometry_ok=bond <= 0.05 and bend <= 15 and offset <= 0.2 and deficit <= 10,
    )


def measure(path, site, res, probe, out):
    p = validate(path, site, res)
    hs = names(res, site)
    contacts = []
    issues = audit(str(path), res, res, site, {h: p[h] for h in hs}, contact_details=contacts)
    probe_audit(probe, path, dict(site=site, names=[FRAME[res][-1]]), out)
    atoms = inventory(out.with_suffix(".pdb").read_bytes())
    with gzip.open(out.with_suffix(".txt.gz"), "rt") as stream:
        pairs = severe(stream.read(), {k: line.decode() for k, line in atoms.items()})
    local = sorted(pair for pair in pairs if any((*site, h) in pair for h in hs))
    return dict(
        **geometry(res, site, p),
        issues=";".join(issues),
        clashes=len(contacts),
        contacts=json.dumps(sorted(contacts, key=lambda r: (r["target"], r["partner"]))),
        probe_pairs=json.dumps(local),
        probe_clashes=len(local),
    )


def run_case(case, res, folder, probe, row):
    path = Path(case["input"]).parent / "shared-heavy/prepared.pdb"
    parent = Path(case["parent"]).read_bytes()
    source = Path(case["input"]).read_bytes()
    if sha(parent) != case["parent_sha"] or sha(source) != case["source_sha"]:
        raise ValueError("source changed")
    if json.loads((path.parent / "execution.json").read_bytes())["rc"]:
        raise ValueError("failed preparation")
    raw = path.read_bytes()
    dat = path.with_suffix(".dat")
    record = DatRecord.load(dat)
    row.update(prepared_sha=sha(raw), dat_sha=sha(dat.read_bytes()))
    atoms, ref, masked = map(inventory, (raw, parent, source))
    sites = (
        [tuple(case["targets"][0]["site"])]
        if res == "GLN"
        else list(dict.fromkeys(k[:3] for k, line in atoms.items() if line[17:20] == b"ASN"))
    )
    skipped = []
    for site in sites:
        try:
            if res == "GLN":
                expected = {(*site, x) for x in FRAME[res]}
                if (
                    not expected <= ref.keys()
                    or expected & masked.keys()
                    or (*site, "CB") not in masked
                ):
                    raise ValueError("unexpected GLN after-CB mask")
            if res == "ASN":
                for a in authority(res, res, *site).state.graph.atoms:
                    k = (*site, a.name)
                    if a.element != "H" and (
                        k in record.added_keys()
                        or any(
                            k not in table
                            or table[k][16:20] != b" ASN"
                            or float(table[k][54:60]) != 1
                            or xyz(table[k]) != xyz(atoms[k])
                            for table in (ref, masked)
                        )
                    ):
                        raise ValueError("incomplete or changed ASN")
            if any((*site, h) in masked for h in names(res, site)):
                raise ValueError("source already has amide H")
            validate(path, site, res)
            result = rewrite(raw, record, res, site)
            break
        except (KeyError, ValueError) as error:
            skipped.append((site, str(error)))
    row["skipped"] = json.dumps(skipped)
    if not sites:
        raise ValueError(f"no {res} in prepared structure")
    if len(skipped) == len(sites):
        raise ValueError("no eligible site")
    row.update(chain=site[0], resid=site[1], icode=site[2], cis=names(res, site)[0])
    folder.mkdir()
    after = folder / "trial.pdb"
    after.write_bytes(result)
    moved = {(*site, h) for h in names(res, site)}

    def fixed(data):
        return [
            l[:30] + l[54:] if l.startswith(b"ATOM  ") and key(l) in moved else l
            for l in data.splitlines(True)
        ]

    row.update(
        trial_sha=sha(result),
        fixed=fixed(raw) == fixed(after.read_bytes()),
        repeat=result == rewrite(raw, record, res, site) == rewrite(result, record, res, site),
    )
    if not row["fixed"] or not row["repeat"]:
        raise ValueError("fixed bytes or repeat")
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
    root.mkdir()
    rows = []
    for panel, _ in PANELS:
        cases = json.loads((Path("tmp") / panel / "plan.json").read_bytes())
        for digest in dict.fromkeys(c["parent_sha"] for c in cases):
            group = [c for c in cases if c["parent_sha"] == digest]
            gln = [c for c in group if c["depth"] == "after-CB" and c["targets"][0]["res"] == "GLN"]
            for res, case in [("GLN", c) for c in gln] + [("ASN", (gln or group)[0])]:
                row = dict(
                    panel=panel,
                    case=case["label"],
                    parent_sha=digest,
                    source_sha=case["source_sha"],
                    res=res,
                    scope="NH2 only; fixed heavy; asymmetric unit; no relaxation; graph ideal naming",
                    geometry_limits="1.01 +/-0.05 A; 120 +/-15 deg; deficit <=10 deg; H to four-heavy plane <=0.2 A",
                    clash_limits="NH2 H only; vdW overlap >=0.9 A beyond 3 bonds; nuclear Probe 2.18 >=0.4 A excluding hb and water",
                )
                rows.append(row)
                try:
                    run_case(case, res, root / (case["label"] + "-" + res), probe, row)
                except (ValueError, KeyError, OSError, subprocess.CalledProcessError) as error:
                    row["failure"] = f"{type(error).__name__}: {error}"
    with (root / "results.csv").open("x") as stream:
        writer = csv.DictWriter(stream, fieldnames=dict.fromkeys(k for row in rows for k in row))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main(Path(sys.argv[1]), sys.argv[2])
