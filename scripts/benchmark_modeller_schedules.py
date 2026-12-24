"""Explore one change at a time to the serial MODELLER 10.8 schedule.

Each child uses a fresh process. Only this experiment changes the schedules.
Keep both candidates, their diagnostics and the per-stage timings on disk.
"""

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

from benchmark_modeller_alignment import ROOT, prepare
from benchmark_modeller_workers import diagnose
from check_modeller_performance import FIXTURES, held_out_rmsd

ARMS = ("default", "fast_cg", "no_initial_md", "very_fast_loop")
CHILD = """
import sys
import modeller
from modeller.automodel import autosched, refine
from dvbfixer.model.modeller_classes import PinnedLoopModel
from dvbfixer.cli import main
if modeller.__version__ != '10.8':
    raise RuntimeError('This experiment requires MODELLER 10.8')
arm = sys.argv.pop(1)
original = PinnedLoopModel.make
def make(self):
    if arm == 'fast_cg':
        self.library_schedule = autosched.fast
    elif arm == 'no_initial_md':
        self.md_level = None
    elif arm == 'very_fast_loop':
        self.loop.md_level = refine.very_fast
    return original(self)
PinnedLoopModel.make = make
main()
"""


def run(folder: Path, source: Path, case: str, arm: str) -> dict:
    folder.mkdir()
    with (folder / "run.log").open("wb") as stream:
        subprocess.run(
            [sys.executable, "-c", CHILD, arm, "model", str(source), "--num-output", "2",
             "--timings-json", "timings.json", "-o", "result.pdb"],
            env=dict(os.environ, PYTHONPATH=str(ROOT / "src"), TMPDIR=str(folder)),
            cwd=folder, stdout=stream, stderr=subprocess.STDOUT, timeout=600, check=True,
        )
    timings = json.loads((folder / "timings.json").read_text())
    stages = {row["name"]: row["inclusive_seconds"] for row in timings["stages"]}
    record = {"case": case, "arm": arm, "total": timings["total_seconds"],
              "initial": stages["modeller.initial"], "loops": stages["modeller.loops"],
              "candidates": []}
    for rank in (1, 2):
        candidate = diagnose(ROOT, folder, rank)
        if case != "1FR2":
            candidate["ca_rmsd"] = held_out_rmsd(
                FIXTURES / f"{case}.pdb", folder / f"result_{rank}.pdb",
            )
        record["candidates"].append(candidate)
    return record


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--repeats", type=int, default=2)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats must be positive")
    root = args.directory.resolve()
    root.mkdir(parents=True)
    records = []
    for case in ("1UBQ", "1FR2", "1TIM"):
        source = prepare(case, root)
        for repeat in range(args.repeats):
            for arm in reversed(ARMS) if repeat % 2 else ARMS:
                folder = root / f"{case}-{arm}-{repeat}"
                record = run(folder, source, case, arm)
                record["repeat"] = repeat
                records.append(record)
                (root / "results.json").write_text(json.dumps(records, indent=2, allow_nan=False) + "\n")
                print(folder.name, round(record["total"], 2), record["candidates"][0]["summary"], flush=True)


if __name__ == "__main__":
    main()
