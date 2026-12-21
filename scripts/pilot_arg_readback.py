"""Rebuild frozen ARG choices and share one full preparation per distinct pose."""

import csv
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from dvbfixer.ffutils.dat import DatRecord
from scripts.chemical_reconstruction_geometry_comparison import topology
from scripts.probe_arg_coverage import NAMES, errors, freeze
from scripts.probe_crystal_colony import stage
from scripts.probe_grid_strict import (
    check_pose,
    hydrogen_bonds,
    image_gap,
    inventory,
    ownership,
    verify_stage,
)
from scripts.probe_h_ranked_rotamers import baseline_readback
from scripts.probe_public_branch_panel import sha, xyz
from scripts.probe_shared_heavy_panel import execute

PANELS = (
    ("holdout-dec21-new/panel", "crystal-holdout-01"),
    ("expanded-qual-x25/panel", "expanded-qual-x25/grid"),
    ("ab-grid-dec21/panel", "ab-grid-dec21/grid"),
)


def build(root):
    root.mkdir()
    panels = {}
    for folder, grid in PANELS:
        panel = Path("tmp") / folder
        for case in json.loads((panel / "plan.json").read_bytes()):
            if case["targets"][0]["res"] != "ARG":
                continue
            points, pools = freeze(panel, Path("tmp") / grid, case)
            data = {
                str(i): dict(zip(NAMES, points[i].tolist(), strict=True)) for i in pools["clear"]
            }
            digest = case["source_sha"]
            if digest in panels:
                raise ValueError("duplicate source")
            panels[digest] = dict(
                case=case, poses=data, first=pools["top"][0], spread=pools["spread"]
            )
    (root / "grid.json").write_text(json.dumps(panels))


def selections(panels, rows):
    seen = set()
    for row in rows:
        digest = row["source_sha"]
        panel = panels[digest]
        if digest in seen or panel["case"]["label"] != row["case"]:
            raise ValueError("wrong or repeated case")
        seen.add(digest)
        i = row["index"]
        if i and i not in panel["poses"]:
            raise ValueError("index outside admissible grid")
        yield panel, i


def run(root, method, table=None):
    panels = json.loads((root / "grid.json").read_bytes())
    if table is None:
        rows = [
            dict(case=p["case"]["label"], source_sha=d, index=str(p["first"]))
            for d, p in panels.items()
        ]
    else:
        with table.open() as stream:
            rows = list(csv.DictReader(stream))
    picks = list(selections(panels, rows))
    tasks = []
    chosen = []
    for panel, i in picks:
        case = panel["case"]
        source = Path(case["input"]).read_bytes()
        if sha(source) != case["source_sha"]:
            raise ValueError("mask changed")
        row = dict(case=case["label"], method=method, source_sha=case["source_sha"], index=i)
        chosen.append(row)
        if not i:
            continue
        folder = root / case["label"] / i
        pose = panel["poses"][i]
        if not folder.exists():
            path = stage(case, source, pose, folder)
            tasks.append(dict(input=str(path.resolve()), targets=case["targets"]))
        staged = (folder / "input.pdb").read_bytes()
        verify_stage(case, source, pose, staged)
        meta = DatRecord.load(folder / "input.dat")
        site = case["targets"][0]["site"]
        if not ownership(staged, meta) or meta.added_keys() != {(*site, n) for n in NAMES}:
            raise ValueError("invalid upstream metadata")
        row["staged_sha"] = sha(staged)
    with (root / f"{method}.json").open("x") as f:
        json.dump(chosen, f)
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(execute, tasks))
    for row, (panel, i) in zip(chosen, picks, strict=True):
        if not i:
            row["failed"] = "no proposal"
            continue
        case = panel["case"]
        (target,) = case["targets"]
        site = tuple(target["site"])
        folder = root / case["label"] / i
        path = folder / "shared-heavy/prepared.pdb"
        source = Path(case["input"]).read_bytes()
        if (
            sha(source) != row["source_sha"]
            or sha((folder / "input.pdb").read_bytes()) != row["staged_sha"]
        ):
            raise ValueError("changed input")
        if not path.exists() or json.loads((path.parent / "execution.json").read_bytes())["rc"]:
            row["failed"] = "unpublished"
        else:
            raw = path.read_bytes()
            if not check_pose(raw, site, panel["poses"][i]):
                raise ValueError("changed pose")
            checks = baseline_readback(path, source, target)
            checks["metadata"] = ownership(raw, DatRecord.load(path.with_suffix(".dat")))
            checks["hydrogen_bonds"] = hydrogen_bonds(*topology(str(path)))
            checks["images"] = image_gap(source, raw, {(*site, n) for n in NAMES}) > 0
            row.update(
                failed=";".join(k for k, v in checks.items() if not v),
                pdb_sha=sha(raw),
                dat_sha=sha(path.with_suffix(".dat").read_bytes()),
            )
        parent = Path(case["parent"]).read_bytes()
        if sha(parent) != case["parent_sha"]:
            raise ValueError("changed parent")
        ref = inventory(parent)
        row["sym_rmsd"] = float(
            errors(
                np.array([[panel["poses"][i][n] for n in NAMES]]),
                np.array([xyz(ref[*site, n]) for n in NAMES]),
            )[0]
        )
    with (root / f"{method}.csv").open("x") as f:
        w = csv.DictWriter(
            f, fieldnames=dict.fromkeys(k for row in chosen for k in row), lineterminator="\n"
        )
        w.writeheader()
        w.writerows(chosen)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    if sys.argv[2] == "build":
        build(root)
        run(root, "support")
    else:
        run(root, sys.argv[2], Path(sys.argv[3]))
