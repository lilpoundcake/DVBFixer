"""Private controlled H replay. Each CLI invocation runs in its own process."""

import json
import os
import random
import subprocess
import sys
from pathlib import Path
from unittest.mock import patch

from scripts.probe_h_repeat_dec21 import FLAGS, SEED


def worker(folder, args):
    import numpy as np
    import openmm as mm
    import openmm.app.modeller as mod

    from dvbfixer.cli import main

    original, context = mod.Modeller.addHydrogens, mod.Context
    platforms = []

    def trace(*a, **kwargs):
        obj = context(*a, **kwargs)
        p = obj.getPlatform()
        platforms.append([p.getName(), p.getPropertyValue(obj, "Threads")])
        (folder / "platforms.json").write_text(json.dumps(platforms))
        return obj

    def explicit(self, *a, **kwargs):
        if "platform" in kwargs or len(a) >= 4:
            raise ValueError("unexpected platform argument")
        return original(self, *a, platform=mm.Platform.getPlatformByName("CPU"), **kwargs)

    random.seed(SEED)
    np.random.seed(SEED)
    sys.argv = ["dvbfixer", *args]
    with patch.object(mod, "Context", trace), patch.object(mod.Modeller, "addHydrogens", explicit):
        return main()


def execute(case):
    path = Path(case["input"])
    folder = path.parent / "shared-heavy"
    folder.mkdir()
    cmd = [
        sys.executable,
        "-m",
        "scripts.dec22_cpu",
        "worker",
        str(folder),
        "prepare",
        str(path),
        "-o",
        str(folder / "prepared.pdb"),
        *FLAGS,
    ]
    env = dict(
        os.environ,
        PYTHONHASHSEED=str(SEED),
        OPENMM_CPU_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        TMPDIR=str(folder),
    )
    with (folder / "run.log").open("x") as log:
        rc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, env=env).returncode
    (folder / "execution.json").write_text(json.dumps(dict(command=cmd, rc=rc, seed=SEED)))
    if not rc:
        platforms = json.loads((folder / "platforms.json").read_bytes())
        if not platforms or any(pair != ["CPU", "1"] for pair in platforms):
            raise ValueError("unexpected H platform")


def replay(root, method, grid, table, probe):
    from scripts import pilot_arg_crosscheck, pilot_arg_probe, pilot_arg_readback
    from scripts.probe_crystal_colony import staged_bytes
    from scripts.probe_grid_strict import sha
    from scripts.trial_summary import read
    from scripts.trial_transfer import write

    root.mkdir(exist_ok=True)
    panels = json.loads(grid.read_bytes())
    target = root / "grid.json"
    cache = json.loads(target.read_bytes()) if target.exists() else {}
    picks = read(table)
    if {r["source_sha"] for r in picks} != set(panels):
        raise ValueError("incomplete picks")
    for row, (panel, i) in zip(picks, pilot_arg_readback.selections(panels, picks), strict=True):
        case = panel["case"]
        entry = cache.setdefault(row["source_sha"], dict(case=case, poses={}))
        if entry["case"] != case:
            raise ValueError("changed case")
        if i:
            pose = panel["poses"][i]
            key = sha(staged_bytes(case, Path(case["input"]).read_bytes(), pose))
            if entry["poses"].setdefault(key, pose) != pose:
                raise ValueError("staging collision")
            row.update(precursor=i, index=key)
    picks_path = root / f"{method}-picks.csv"
    write(picks_path, picks)
    target.write_text(json.dumps(cache))
    with patch.object(pilot_arg_readback, "execute", execute):
        pilot_arg_readback.run(root, method, picks_path)
    if probe:
        pilot_arg_probe.main(root, probe, [root / f"{method}.csv"])
        pilot_arg_crosscheck.main(root, probe)


if __name__ == "__main__":
    if sys.argv[1] == "worker":
        sys.exit(worker(Path(sys.argv[2]), sys.argv[3:]))
    replay(
        Path(sys.argv[1]),
        sys.argv[2],
        Path(sys.argv[3]),
        Path(sys.argv[4]),
        Path(sys.argv[5]) if len(sys.argv) > 5 else None,
    )
