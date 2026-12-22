"""Retrospective ARG naming diagnostic only. No output structures or full-pass calls."""

import csv
import json
import math
from pathlib import Path
from statistics import mean, median

from Bio.PDB.vectors import Vector, calc_dihedral

from scripts.light_arg_seed import panel, seed

GRIDS = {
    "light-seed-history-01": "2e21ffde99a40be7b17e84c205714ce7a4c5905c73a73a0c38ce879ea074a2e6",
    "light-seed-01": "4b4a246cacd43abebcc965e8c86ca4d69400948ba56f7d80a85c79e3a0014d06",
}
NAMES = ("CD", "CG", "CZ", "NE", "NH1", "NH2")


def geometry(points, prefix):
    row = {}
    for n in ("NH1", "NH2"):
        vectors = [Vector(points[k]) for k in ("CD", "NE", "CZ", n)]
        row[f"{prefix}_{n}_deg"] = math.degrees(calc_dihedral(*vectors))
        row[f"{prefix}_CD_{n}_A"] = math.dist(points["CD"], points[n])
    return row


def flip(p):
    return p | {"NH1": p["NH2"], "NH2": p["NH1"]}


def cis_view(p):
    """Only for the six generated heavy atoms. Refuse ambiguous geometry."""
    g = geometry(p, "winner")
    a, b = (abs(g[f"winner_{n}_deg"]) for n in ("NH1", "NH2"))
    if a < 90 < b:
        return p, False
    if b < 90 < a:
        return flip(p), True
    raise ValueError(g)


def poses(path, digest, site):
    atoms = panel.inventory(panel.checked(path, digest))
    return {n: list(panel.xyz(atoms[*site, n])) for n in NAMES}


def predictions():
    for archive, digest in GRIDS.items():
        root = Path("tmp") / archive
        grid = json.loads(panel.checked(root / "grid.json", digest))
        with (root / "reconciled.csv").open() as f:
            records = {r["source_sha"]: r for r in csv.DictReader(f)}
        if records.keys() != grid.keys():
            raise ValueError(archive)
        for key, entry in grid.items():
            case, record = entry["case"], records[key]
            (target,) = case["targets"]
            site = tuple(target["site"])
            if target["res"] != "ARG" or sorted(target["names"]) != list(NAMES):
                raise ValueError(target)
            initial = seed(panel.checked(case["input"], key), site)
            row = dict(archive=archive, case=case["label"], source_sha=key, index=record["index"])
            row.update(geometry(initial, "seed"))
            winner = view = None
            if entry["poses"]:
                winner = poses(root / key / "winner.pdb", record["staged_sha"], site)
                if entry["poses"] != {record["index"]: winner}:
                    raise ValueError(key)
                view, row["swap"] = cis_view(winner)
                row.update(geometry(winner, "winner"))
            elif record["index"]:
                raise ValueError(key)
            yield row, case, site, record, winner, view


def score(p, ref):
    def rms(q):
        return math.sqrt(math.fsum(math.dist(q[n], ref[n]) ** 2 for n in NAMES) / len(NAMES))

    exact = rms(p)
    return exact, min(exact, rms(flip(p)))


def main():
    frozen = list(predictions())  # Complete every naming decision before reading parents.
    rows = []
    for row, case, site, record, winner, view in frozen:
        parent = poses(case["parent"], case["parent_sha"], site)
        row.update(geometry(parent, "parent"))
        if winner:
            exact, sym = score(winner, parent)
            cis, sym_cis = score(view, parent)
            if sym != sym_cis or any(
                abs(v - float(record[k])) > 1e-10
                for k, v in (("exact_rmsd", exact), ("sym_rmsd", sym))
            ):
                raise ValueError(row)
            row.update(exact_A=exact, cis_exact_A=cis, sym_A=sym, cis_sym_A=sym_cis)
        rows.append(row)
    if len({r["source_sha"] for r in rows}) != 34 or sum("swap" in r for r in rows) != 32:
        raise ValueError("unexpected archive population")
    out = Path("tmp/ccd-naming-01")
    out.mkdir(exist_ok=True)
    with (out / "naming.csv").open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=dict.fromkeys(k for r in rows for k in r))
        writer.writeheader()
        writer.writerows(rows)
    for prefix in ("seed", "parent", "winner"):
        subset = [r for r in rows if f"{prefix}_NH1_deg" in r]
        for n in ("NH1", "NH2"):
            angles = [abs(r[f"{prefix}_{n}_deg"]) for r in subset]
            print(prefix, n, "absolute degrees", min(angles), max(angles))
        print("NH1 closer:", sum(r[f"{prefix}_CD_NH1_A"] < r[f"{prefix}_CD_NH2_A"] for r in subset))
    for k in ("exact_A", "cis_exact_A", "sym_A", "cis_sym_A"):
        values = [r[k] for r in rows if k in r]
        print(k, "mean", mean(values), "median", median(values), "<=1", sum(v <= 1 for v in values))


if __name__ == "__main__":
    main()
