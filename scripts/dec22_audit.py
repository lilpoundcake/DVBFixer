"""Reconcile saved ARG choices, hydrogen repeats and all measured heavy edges."""

import gzip
import json
import math
import sys
from pathlib import Path

from scripts.chemical_reconstruction_geometry_comparison import topology
from scripts.pilot_arg_plane import offset
from scripts.pilot_arg_probe import severe
from scripts.probe_arg_coverage import NAMES
from scripts.probe_grid_strict import inventory, xyz
from scripts.probe_h_repeat_dec21 import differences
from scripts.trial_arg_combined import checked
from scripts.trial_summary import read
from scripts.trial_transfer import write


def edges(path, keys):
    _, _, graph = topology(str(path))
    return {tuple(sorted((k, j))) for k in keys for j in graph[k] if j in keys}


def rmsd(p, q):
    def score(a, b):
        order = [*NAMES[:-2], a, b]
        return math.sqrt(
            sum(math.dist(p[k], q[j]) ** 2 for k, j in zip(NAMES, order, strict=True)) / len(order)
        )

    return min(score("NH1", "NH2"), score("NH2", "NH1"))


def path_for(root, r):
    return root / r["case"] / r["index"] / "shared-heavy/prepared.pdb"


def expanded(prefix, site, expected):
    """Include all rewritten H, including HB2/HB3 attached to retained CB."""
    from scripts.pilot_arg_h import NAMES as hydrogens

    atoms = {
        k: line.decode("ascii")
        for k, line in inventory(prefix.with_suffix(".pdb").read_bytes()).items()
    }
    with gzip.open(prefix.with_suffix(".txt.gz"), "rt") as stream:
        pairs = severe(stream.read(), atoms)
    keys = {(*site, n) for n in set(NAMES) | hydrogens}
    old = keys - {(*site, n) for n in ("HB2", "HB3")}
    if sum(bool(old.intersection(p)) for p in pairs) != int(expected):
        raise ValueError("local contact attribution changed")
    return sum(bool(keys.intersection(p)) for p in pairs)


def verify(root, r, case):
    site = tuple(case["targets"][0]["site"])
    mask = {(*site, n) for n in NAMES}
    path = path_for(root, r)
    if r["case"] != case["label"] or case["source_sha"] != r["source_sha"]:
        raise ValueError("case identity mismatch")
    parent = inventory(checked(case["parent"], case["parent_sha"]))
    source = inventory(checked(case["input"], r["source_sha"]))
    if parent.keys() - source.keys() != mask or any(parent[k] != v for k, v in source.items()):
        raise ValueError("unexpected parent edits")
    data = inventory(checked(path, r["pdb_sha"]))
    checked(path.with_suffix(".dat"), r["dat_sha"])
    observed = set(source)
    same = all(
        xyz(data[k]) == xyz(source[k]) and data[k][76:78] == source[k][76:78] for k in observed
    )
    graph = edges(case["input"], observed) == edges(path, observed)
    all_edges = edges(case["parent"], parent.keys()) == edges(path, parent.keys())
    pose = {n: xyz(data[*site, n]) for n in NAMES}
    ref = {n: xyz(parent[*site, n]) for n in NAMES}
    if not math.isclose(rmsd(pose, ref), float(r["sym_rmsd"]), abs_tol=1e-9, rel_tol=0):
        raise ValueError("RMSD mismatch")
    after = root / "analytical" / r["pdb_sha"]
    checked(after / "prepared.pdb", r["after_sha"])
    checked(after / "prepared.dat", r["dat_sha"])
    return dict(
        observed=same,
        observed_edges=graph,
        full_edges=all_edges,
        cd_offset=offset(pose),
        exact_rmsd=math.sqrt(sum(math.dist(pose[k], ref[k]) ** 2 for k in NAMES) / len(NAMES)),
        ne_cz=math.dist(pose["NE"], pose["CZ"]),
        wide=expanded(root / "probe" / r["pdb_sha"], site, r["local"]),
        after_wide=expanded(after / "probe", site, r["after_local"]),
    )


def reconcile(root, methods, out):
    panels = json.loads((root / "grid.json").read_bytes())
    records_by_pose = read(root / "analytical/paired.csv")
    paired = {(x["method"], x["source_sha"]): x for x in records_by_pose}
    if len(paired) != len(records_by_pose):
        raise ValueError("duplicate readback")
    rows = []
    for method in methods:
        records = read(root / f"{method}.csv")
        for arm in ["shared-heavy", "legacy"] if method == "controls" else [method]:
            subset = [x for x in records if x["method"] == arm]
            if len(subset) != len(panels) or {r["source_sha"] for r in subset} != panels.keys():
                raise ValueError(f"incomplete {arm}")
            for r in subset:
                digest = r["source_sha"]
                if r.get("pdb_sha"):
                    rec = paired.pop((arm, digest))
                    if any(rec[k] != v for k, v in r.items()):
                        raise ValueError("readback changed")
                    rec.update(verify(root, rec, panels[digest]["case"]))
                    if not all(rec[k] for k in ("observed", "observed_edges", "full_edges")):
                        raise ValueError("observation or topology drift")
                    rows.append(rec)
                else:
                    rows.append(r)
    if paired:
        raise ValueError("unaccounted readback")
    write(out, rows)


def repeat(first, second, out):
    rows = []
    for a, b in zip(read(first / "radial.csv"), read(second / "radial.csv"), strict=True):
        if any(a[k] != b[k] for k in ("source_sha", "staged_sha", "case")):
            raise ValueError("changed stage")
        coords = []
        for root, r in ((first, a), (second, b)):
            path = path_for(root, r)
            platforms = json.loads(path.with_name("platforms.json").read_bytes())
            if not platforms or any(v != ["CPU", "1"] for v in platforms):
                raise ValueError("invalid CPU control")
            data = inventory(checked(path, r["pdb_sha"]))
            checked(path.with_suffix(".dat"), r["dat_sha"])
            coords.append({k: xyz(v) for k, v in data.items() if v[76:78].strip() == b"H"})
        rows.append(
            dict(
                a,
                second_pdb=b["pdb_sha"],
                second_dat=b["dat_sha"],
                second_failed=b["failed"],
                hydrogens=len(coords[0]),
                **differences(*coords),
            )
        )
    write(out, rows)


if __name__ == "__main__":
    if sys.argv[1] == "repeat":
        repeat(*map(Path, sys.argv[2:]))
    else:
        reconcile(Path(sys.argv[1]), sys.argv[3:], Path(sys.argv[2]))
