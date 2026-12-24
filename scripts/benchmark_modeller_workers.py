"""Compare two checkouts and opt-in MODELLER workers in isolated subprocesses.

Run with the licensed environment (including psutil). The baseline checkout
must support model --num-output. The candidate checkout supplies diagnose.
"""

import argparse
import hashlib
import json
import os
import signal
import statistics
import subprocess
import sys
import time
from pathlib import Path

import psutil
from benchmark_modeller_alignment import prepare

CASES = ("1UBQ", "1FR2", "1TIM")


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def environment(checkout: Path, folder: Path) -> dict[str, str]:
    return dict(os.environ, PYTHONPATH=str(checkout / "src"), TMPDIR=str(folder))


def measure(checkout: Path, folder: Path, source: Path, parallel: bool) -> dict:
    folder.mkdir()
    args = [sys.executable, "-m", "dvbfixer.cli", "model", str(source),
            "-n", "2", "--num-loops", "2", "--num-output", "4", "-o", "result.pdb"]
    if parallel:
        args.extend(["--modeller-workers", "2"])
    log = folder / "model.log"
    peak = 0
    with log.open("wb") as stream:
        start = time.monotonic()
        proc = subprocess.Popen(args, cwd=folder, env=environment(checkout, folder),
                                start_new_session=True, stdout=stream, stderr=subprocess.STDOUT)
        try:
            parent = psutil.Process(proc.pid)
            while proc.poll() is None:
                try:
                    processes = [parent, *parent.children(recursive=True)]
                except psutil.NoSuchProcess:
                    break
                total = 0
                for child in processes:
                    try:
                        total += child.memory_info().rss
                    except psutil.NoSuchProcess:
                        continue
                peak = max(peak, total)
                if time.monotonic() - start > 900:
                    raise TimeoutError(str(log))
                try:
                    proc.wait(timeout=0.05)
                except subprocess.TimeoutExpired:
                    pass
            proc.wait()
        except BaseException:
            if proc.poll() is None:
                os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
            raise
        elapsed = time.monotonic() - start
    if proc.returncode:
        raise RuntimeError(f"model exited {proc.returncode}: {log}")
    scores = [line.split() for line in log.read_text().splitlines() if line.startswith("target.B")]
    if len(scores) != 6:
        raise RuntimeError(f"Expected two initial and four loop scores: {log}")
    return {"wall_s": elapsed, "peak_tree_rss_mib": peak / 2**20, "scores": scores,
            "hashes": {f"result_{i}.{ext}": digest(folder / f"result_{i}.{ext}")
                       for i in range(1, 5) for ext in ("pdb", "dat")}}


def diagnose(checkout: Path, folder: Path, rank: int) -> dict:
    result = subprocess.run(
        [sys.executable, "-m", "dvbfixer.cli", "diagnose", f"result_{rank}.pdb", "--format", "json"],
        cwd=folder, env=environment(checkout, folder), capture_output=True, timeout=180,
    )
    (folder / f"diagnose-{rank}.json").write_bytes(result.stdout)
    (folder / f"diagnose-{rank}.log").write_bytes(result.stderr)
    if result.returncode not in (0, 1):
        raise RuntimeError(f"diagnose failed: {folder}, rank {rank}")
    report = json.loads(result.stdout)
    if not report["chirality"]["checked"] or report["steric"]["status"] != "complete":
        raise RuntimeError(f"incomplete diagnostics: {folder}, rank {rank}")
    return {key: report[key] for key in ("n_atoms", "n_residues", "chirality", "summary")}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--repeats", type=int, default=2)
    parser.add_argument("--case", choices=CASES, action="append")
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats must be positive")
    root = args.output.resolve()
    old, new = args.baseline.resolve(), args.candidate.resolve()
    arms = {"baseline": old, "serial": new, "parallel": new}
    revisions = {}
    for arm, checkout in arms.items():
        if not (checkout / "src/dvbfixer/cli.py").is_file():
            parser.error(f"not a dvbfixer checkout: {checkout}")
        revisions[arm] = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=checkout, text=True,
        ).strip()
    root.mkdir(parents=True)
    records = []
    failures = []
    for case in args.case or CASES:
        source = prepare(case, root)
        runs = {arm: [] for arm in arms}
        for repeat in range(args.repeats):
            for arm in (reversed(arms) if repeat % 2 else arms):
                folder = root / f"{case}-{arm}-{repeat}"
                record = measure(arms[arm], folder, source, arm == "parallel")
                record.update(case=case, arm=arm, repeat=repeat, source_sha256=digest(source))
                runs[arm].append(record)
                records.append(record)
                print(folder.name, round(record["wall_s"], 2), round(record["peak_tree_rss_mib"]), flush=True)
                (folder / "metrics.json").write_text(json.dumps(record, indent=2))
        for arm, samples in runs.items():
            reference = runs["parallel" if arm == "parallel" else "baseline"][0]
            for sample in samples:
                if any(sample[key] != reference[key] for key in ("hashes", "scores")):
                    failures.append(f"{case}-{arm}-{sample['repeat']}: output or score mismatch")
            folder = root / f"{case}-{arm}-0"
            samples[0]["diagnostics"] = [diagnose(new, folder, i) for i in range(1, 5)]
            if any(d["chirality"]["d_isomer_error"] for d in samples[0]["diagnostics"]):
                failures.append(f"{case}-{arm}: D-Cα")
            print(case, arm, {k: statistics.median(s[k] for s in samples)
                              for k in ("wall_s", "peak_tree_rss_mib")}, flush=True)
        (root / "summary.json").write_text(json.dumps(
            {"revisions": revisions, "runs": records, "failures": failures}, indent=2,
        ) + "\n")
    if failures:
        raise SystemExit("\n".join(failures))


if __name__ == "__main__":
    main()
