"""Verify paired grids and published target coordinates before reporting hidden-pose errors."""

import csv
import json
import math
import sys
from pathlib import Path

from scripts.probe_public_branch_panel import key, records, xyz


def summarize(root, output):
    with (root / "scores.csv").open() as f:
        runs = {(r["case"], r["arm"]): r for r in csv.DictReader(f)}
    if (root / "current.csv").exists():
        with (root / "current.csv").open() as f:
            runs.update({(r["case"], r["arm"]): r for r in csv.DictReader(f)})
    rows = []
    for spec in json.loads((root / "plan.json").read_bytes()):
        label = spec["label"]
        row = dict(
            site=label,
            subset="replay" if spec["replay"] else "new",
            source_sha256=spec["source_sha"],
        )
        folder = root / label
        prior = folder / "axis-prior"

        def coords(path, site=tuple(spec["site"])):
            return {key(l)[3]: xyz(l) for l in records(path.read_bytes()) if key(l)[:3] == site}

        tips = [spec["tip"], "CG2"]
        truth = coords(Path(spec["original"]))

        def error(points, truth=truth, tips=tips):
            return math.sqrt(sum(math.dist(points[a], truth[a]) ** 2 for a in tips) / 2)

        grid = None
        if (folder / "axis/pool.json").exists():
            grid = json.loads((folder / "axis/pool.json").read_bytes())
            row["candidates"] = len(grid["candidates"])
            row["best_available"] = min(error(p) for p in grid["candidates"].values())
        selection = prior / "selection.json"
        if selection.exists():
            if grid != json.loads((prior / "pool.json").read_bytes()):
                raise ValueError(f"{label}: different candidate pools")
            winner = json.loads(selection.read_bytes())["selected"]
            row["switched"] = winner != grid["base"]
        for arm, name in (
            ("axis", "axis"),
            ("axis-prior", "ref"),
            ("legacy", "legacy"),
            ("current", "current"),
        ):
            r = runs[label, arm]
            row[name + "_published"] = r["published"]
            row[name + "_restored"] = r["restored"]
            row[name + "_dat"] = r["dat_exact"]
            row[name + "_observed_lines"] = r["source_lines_preserved"]
            row[name + "_particles"] = r["particles"]
            row[name + "_pass"] = (
                r["particles"] != ""
                and r["local"] == "[]"
                and r["targets_owned"] == "True"
                and r["dat_exact"] == "True"
            )
            row[name + "_local"] = r["local"]
            row[name + "_error"] = r["rmsd"]
            row[name + "_sym"] = r["symmetric"]
            row[name + "_reason"] = r.get("reason") or r.get("system_error") or ""
            if (
                r["published"] == "True"
                and grid
                and (arm == "axis" or (arm == "axis-prior" and selection.exists()))
            ):
                idx = grid["base"] if arm == "axis" else winner
                points = grid["candidates"][str(idx)]
                final = coords(folder / arm / "prepared.pdb")
                row[name + "_selected_error"] = error(points)
                row[name + "_postselection_motion"] = max(
                    math.dist(final[a], points[a]) for a in tips
                )
        rows.append(row)
    with output.open("x") as f:
        writer = csv.DictWriter(
            f, fieldnames=dict.fromkeys(k for r in rows for k in r), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    summarize(Path(sys.argv[1]), Path(sys.argv[2]))
