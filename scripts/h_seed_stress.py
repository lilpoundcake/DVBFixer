"""Private six-case H stability control; freeze, prepare, then audit."""

import json
import os
import random
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from unittest.mock import patch

import numpy as np

from scripts import cis_contact as archive
from scripts.cis_contact import checked, read, sha, trial, write

ROOT = Path("tmp/h-seed-stress-01")
BASE = archive.ROOT
CASES = ("1BM8", "1REX", "1RCB", "1B8E", "1BGF", "1HEL")
SEEDS = (41, 42, 43)
CPU = trial.dec22_cpu
RULE = """Archived CPU refined_bonus cis only, including reused stages.
No replacement, selection or reranking. All six cases x three fresh seeds.
Python/NumPy and hash seed per worker, reset at first H call; CPU Threads=1,
two workers maximum. Require identical named generated heavy coordinates,
observations, graph and .dat. Same pre/post analytical ARG H checks and
expanded Probe including HB2/HB3. Quality = broad + site + zero expanded
severe; hits additionally require symmetric or exact RMSD <=1 A.
Keep all refusals in 18. No water follow-up or new deposits."""


def plan():
    trial.verify(BASE)
    grid = json.loads((BASE / "grid.json").read_bytes())
    old = archive.records(BASE)
    decisions = read(BASE / "decisions.csv")
    cases = {}
    for code in CASES:
        (pick,) = [p for p in decisions if p["case"][5:9] == code]
        d = pick["source_sha"]
        row = old[d, "cis"]
        folder = archive.cpu(BASE, row, pick)
        case = grid[d]["case"]
        checked(case["input"], d)
        pose = grid[d]["poses"]["cis"]
        trial.verify_stage(
            case, Path(case["input"]).read_bytes(), pose, checked(folder / "input.pdb", pick["cis"])
        )
        cases[code] = dict(
            pick=pick,
            baseline=row,
            case=case,
            pose=pose,
            input_dat=sha((folder / "input.dat").read_bytes()),
        )
    return dict(
        rule=RULE,
        flags=CPU.FLAGS,
        cases=cases,
        seeds=list(SEEDS),
        probe=sha(Path(trial.panel.PROBE).read_bytes()),
    )


def freeze():
    data = json.dumps(plan(), indent=2, sort_keys=True).encode()
    ROOT.mkdir()
    (ROOT / "plan.json").write_bytes(data)
    (ROOT / "plan.sha256").write_text(f"{sha(data)}  plan.json\n")
    print(sha(data))


def frozen():
    data = checked(ROOT / "plan.json", (ROOT / "plan.sha256").read_text().split()[0])
    if json.loads(data) != plan():
        raise ValueError("protocol or archive changed")
    return json.loads(data)["cases"]


def worker(seed, folder, args):
    import openmm.app.modeller as mod

    if seed not in SEEDS or os.environ["PYTHONHASHSEED"] != str(seed):
        raise ValueError("wrong seed")
    original = mod.Modeller.addHydrogens
    log = []

    def traced(*a, **kw):
        if not log:
            random.seed(seed)
            np.random.seed(seed)
        state = np.random.get_state()
        entry = dict(
            seed=seed, hash_seed=os.environ["PYTHONHASHSEED"], numpy_seed=int(state[1][0]), draws=0
        )
        log.append(entry)
        draw = random.random

        def capture():
            value = draw()
            entry.setdefault("first", value)
            entry["draws"] += 1
            return value

        try:
            with patch.object(mod.random, "random", capture):
                return original(*a, **kw)
        finally:
            (folder / "h-seed.json").write_text(json.dumps(log))

    with patch.object(CPU, "SEED", seed), patch.object(mod.Modeller, "addHydrogens", traced):
        return CPU.worker(folder, args)


def execute(job):
    seed, path = job
    folder = path.parent / "shared-heavy"
    folder.mkdir()
    cmd = [
        sys.executable,
        "-m",
        "scripts.h_seed_stress",
        "worker",
        str(seed),
        str(folder),
        "prepare",
        str(path),
        "-o",
        str(folder / "prepared.pdb"),
        *CPU.FLAGS,
    ]
    env = dict(
        os.environ,
        PYTHONHASHSEED=str(seed),
        OPENMM_CPU_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        TMPDIR=str(folder),
    )
    with (folder / "run.log").open("x") as stream:
        rc = subprocess.run(cmd, env=env, stdout=stream, stderr=subprocess.STDOUT).returncode
    (folder / "execution.json").write_text(json.dumps(dict(command=cmd, seed=seed, rc=rc)))
    print(seed, path.parents[1].name, rc, flush=True)


def prepare():
    cases = frozen()
    jobs = []
    for seed in SEEDS:
        root = ROOT / str(seed)
        root.mkdir()
        grid, rows = {}, []
        for code in CASES:
            item = cases[code]
            row = item["baseline"]
            d = row["source_sha"]
            grid[d] = dict(case=item["case"], poses=dict(cis=item["pose"]))
            rows.append(dict(case=row["case"], source_sha=d, index="cis"))
            folder = root / row["case"] / "cis"
            folder.mkdir(parents=True)
            for name, digest in (
                ("input.pdb", row["staged_sha"]),
                ("input.dat", item["input_dat"]),
            ):
                (folder / name).write_bytes(checked(BASE / row["case"] / "cis" / name, digest))
            jobs.append((seed, (folder / "input.pdb").resolve()))
        (root / "grid.json").write_text(json.dumps(grid))
        write(root / "choices.csv", rows)
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(execute, jobs))


def verify_seed(seed, run, platforms, calls):
    if (
        run["seed"] != seed
        or run["command"][4] != str(seed)
        or run["command"][-len(CPU.FLAGS) :] != CPU.FLAGS
        or not platforms
        or any(p != ["CPU", "1"] for p in platforms)
        or not calls
        or any(c["seed"] != seed or c["hash_seed"] != str(seed) for c in calls)
        or calls[0]["numpy_seed"] != seed
        or calls[0]["draws"] <= 0
        or calls[0]["first"] != random.Random(seed).random()
    ):
        raise ValueError("unverified H seed or platform")


def heavy(raw, site):
    atoms = trial.inventory(raw)
    return {n: atoms[*site, n][30:54] for n in trial.NAMES}


def audit_one(root, seed, item, row):
    old = item["baseline"]
    if any(row[k] != old[k] for k in ("case", "source_sha", "index", "method", "staged_sha")):
        raise ValueError("changed stage")
    path = trial.path_for(root, row)
    folder = path.parent
    stage = checked(folder.parent / "input.pdb", old["staged_sha"])
    checked(folder.parent / "input.dat", item["input_dat"])
    run = json.loads((folder / "execution.json").read_bytes())
    published = bool(row.get("pdb_sha"))
    if published != (run["rc"] == 0):
        raise ValueError("inconsistent publication")
    if published:
        verify_seed(
            seed,
            run,
            json.loads((folder / "platforms.json").read_bytes()),
            json.loads((folder / "h-seed.json").read_bytes()),
        )
        case = item["case"]
        graph = trial.audit_output(root, row, case)
        if graph != trial.audit_output(BASE, old, case) or row["dat_sha"] != old["dat_sha"]:
            raise ValueError("changed graph or metadata")
        site = tuple(case["targets"][0]["site"])
        for base, r in ((BASE, old), (root, row)):
            for pdb in (
                trial.path_for(base, r),
                base / "analytical" / r["pdb_sha"] / "prepared.pdb",
            ):
                if heavy(pdb.read_bytes(), site) != heavy(stage, site):
                    raise ValueError("generated heavy coordinates changed")
        trial.topology.cache_clear()
    result = dict(case=row["case"][5:9], seed=seed, verified=int(published))
    for k in ("failed", "before_site", "wide", "after_failed", "after_site", "after_wide"):
        result[k] = row.get(k, "")
    result.update(trial.outcomes(row, True))
    return result


def audit():
    cases = frozen()
    results = []
    for seed in SEEDS:
        root = ROOT / str(seed)
        if not (root / "cis.csv").exists():
            with patch.object(
                trial.pilot_arg_readback, "execute", side_effect=ValueError("missing stage")
            ):
                trial.pilot_arg_readback.run(root, "cis", root / "choices.csv")
        if not (root / "probe/contacts.csv").exists():
            trial.pilot_arg_probe.main(root, trial.panel.PROBE, [root / "cis.csv"])
        if not (root / "analytical/paired.csv").exists():
            trial.pilot_arg_crosscheck.main(root, trial.panel.PROBE)
        table = root / "readback.csv"
        if not table.exists():
            trial.reconcile(root, ["cis"], table)
        rows = read(table)
        if len(rows) != len(CASES) or {r["case"][5:9] for r in rows} != set(CASES):
            raise ValueError("coverage")
        for r in rows:
            results.append(audit_one(root, seed, cases[r["case"][5:9]], r))
    write(ROOT / "stress.csv", results)


if __name__ == "__main__":
    if sys.argv[1] == "worker":
        sys.exit(worker(int(sys.argv[2]), Path(sys.argv[3]), sys.argv[4:]))
    {"freeze": freeze, "prepare": prepare, "audit": audit}[sys.argv[1]]()
