"""Reconcile from-mask trials; CCD grid numbers have no radial-grid meaning."""

import json
import sys
from pathlib import Path

from dvbfixer.ffutils.dat import DatRecord
from scripts.joint_arg_relax import admitted
from scripts.light_arg_panel import checked, read, write


def collect(folder):
    frozen = json.loads((folder / "freeze.json").read_bytes())
    logs = json.loads(checked(folder / "trace.json", frozen["trace.json"]))
    grid = json.loads(checked(folder / "grid.json", frozen["grid.json"]))
    rows = read(folder / "reconciled.csv")
    results = json.loads((folder / "results.json").read_bytes())
    for log, row, metrics in zip(logs, rows, results, strict=True):
        if any(a[k] != row[k] for a in (log, metrics) for k in ("case", "source_sha", "index")):
            raise ValueError("identity drift")
        d = row["source_sha"]
        case = grid[d]["case"]
        attempts = log["attempts"]
        if len(attempts) != 5 or len({a["index"] for a in attempts}) != 5:
            raise ValueError("incomplete search")
        best = min((a for a in attempts if not a["issues"]), key=lambda a: a["after"], default=None)
        if (best["index"] if best else "") != row["index"]:
            raise ValueError("winner mismatch")
        row.update(
            panel=log["panel"],
            attempts=";".join(f"{a['index']}:{','.join(a['issues']) or 'pass'}" for a in attempts),
        )
        if best:
            if best["output_sha"] != row["staged_sha"]:
                raise ValueError("staged output drift")
            row["start_chi"] = ";".join(map(str, best["chi"]))
        if row.get("pdb_sha"):
            path = folder / "optimized" / d / "prepared.pdb"
            checked(path.with_suffix(".dat"), row["dat_sha"])
            admitted(
                checked(path, metrics["optimized_sha"]),
                checked(case["input"], d),
                case["targets"][0],
                DatRecord.load(path.with_suffix(".dat")),
            )
            row.update(
                opt_sha=metrics["optimized_sha"],
                opt_site=int(metrics["site"]),
                opt_plane=metrics["metrics"]["side_NH_plane_max_A"],
                opt_failed=";".join(metrics["failed"]),
                opt_wide=metrics["expanded"],
                opt_quality=int(metrics["passed"]),
            )
        yield row


if __name__ == "__main__":
    out, *folders = map(Path, sys.argv[1:])
    rows = [r for f in folders for r in collect(f)]
    previous = read(Path("docs/research/arg-joint-fit-2026-12-22.csv"))
    if len(rows) != 34 or {(r["source_sha"], r["panel"]) for r in rows} != {
        (r["source_sha"], r["panel"]) for r in previous
    }:
        raise ValueError("panel coverage")
    write(out, rows)
