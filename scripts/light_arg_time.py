"""Fresh-process timings on the six reused ARG masks. Run from repository root."""

import argparse
import contextlib
import hashlib
import io
import json
import math
import os
import resource
import subprocess
import sys
from pathlib import Path
from statistics import median
from time import perf_counter

GRID = Path("tmp/exposure-run-01/grid.json")
JOINT = Path("tmp/joint-arg-fit-01")
THREADS = dict.fromkeys(
    ("OPENMM_CPU_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
     "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"), "1"
)
MASK = {"CG", "CD", "NE", "CZ", "NH1", "NH2"}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def checked(path, expected):
    data = Path(path).read_bytes()
    if digest(data) != expected:
        raise ValueError(f"SHA-256 mismatch: {path}")
    return data


def starts(trace, sha):
    row, = [r for r in trace if r["source_sha"] == sha]
    ids = [str(a["index"]) for a in row["attempts"]]
    if len(ids) != 5 or len(set(ids)) != 5 or not all(i.isdecimal() for i in ids):
        raise ValueError("Expected five distinct start indices")
    return ids


def jobs(mode):
    grid = json.loads(GRID.read_bytes())
    if len(grid) != 6:
        raise ValueError("Expected six masks")
    trace = json.loads((JOINT / "trace.json").read_bytes()) if mode == "local" else []
    for sha, entry in grid.items():
        case = entry["case"]
        target, = case["targets"]
        if sha != case["source_sha"] or target["res"] != "ARG" or set(target["names"]) != MASK:
            raise ValueError(case["label"])
        checked(case["input"], sha)
        files = []
        if mode == "local":
            for idx in starts(trace, sha):
                path = JOINT / "starts" / sha / f"{idx}.pdb"
                files.append([idx, str(path), digest(path.read_bytes())])
        yield dict(mode=mode, label=case["label"], source_sha=sha, source=case["input"],
                   site=target["site"], files=files)


def atoms(data):
    result = {}
    for line in data.decode().splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            key = (line[21].strip(), line[22:26].strip(), line[26].strip(),
                   line[17:20].strip(), line[12:16].strip())
            xyz = tuple(float(line[i:i+8]) for i in (30, 38, 46))
            if key in result or not all(map(math.isfinite, xyz)):
                raise ValueError(key)
            result[key] = (line[:6], line[76:78].strip(), xyz)
    return result


def audit(source, output, site, allow_h=False):
    before, after = atoms(source), atoms(output)
    expected = {(*site, "ARG", name) for name in MASK}
    extra = after.keys() - before.keys()
    if allow_h:
        extra = {k for k in extra if after[k][1] != "H"}
    if not before or extra != expected:
        raise ValueError(f"Unexpected additions: {extra ^ expected}")
    for key, value in before.items():
        if after.get(key) != value:
            raise ValueError(f"Observation lost or changed: {key}")
    return dict(preserved=len(before), heterogens=sum(v[0] == "HETATM" for v in before.values()),
                output_sha=digest(output))


def pdbfixer_run(data, site):
    from openmm import Platform, __version__
    from openmm.app import PDBFile
    from pdbfixer import PDBFixer

    from dvbfixer.ffutils.geometry import assert_all_l, rebuild_missing_atoms_with_retry

    cpu = Platform.getPlatformByName("CPU")
    if cpu.getPropertyDefaultValue("Threads") != "1":
        raise RuntimeError("CPU Threads must be 1")
    t0 = perf_counter()
    fixer = PDBFixer(pdbfile=io.StringIO(data.decode()), platform=cpu)
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findMissingAtoms()
    t1 = perf_counter()
    rebuild_missing_atoms_with_retry(fixer, verbose=True)
    t2 = perf_counter()
    out = io.StringIO()
    PDBFile.writeFile(fixer.topology, fixer.positions, out, keepIds=True)
    output = out.getvalue().encode()
    t3 = perf_counter()
    assert_all_l(fixer.topology, fixer.positions)
    return dict(openmm=__version__, parse_detect_s=t1-t0, kernel_s=t2-t1,
                serialize_s=t3-t2, bytes_s=t3-t0, **audit(data, output, site))


def local_run(data, site, files):
    from scripts.light_arg import optimize

    inputs = [(idx, checked(path, sha)) for idx, path, sha in files]
    for _, start in inputs:
        audit(data, start, site, allow_h=True)
    results = []
    times = []
    for idx, start in inputs:
        t0 = perf_counter()
        result = optimize(start, site)
        times.append(perf_counter()-t0)
        results.append((idx, result))
    attempts = []
    for idx, result in results:
        if not {"candidate", "hydrogens", "before", "after", "issues", "output"} <= result.keys():
            raise ValueError("Incomplete optimize result")
        attempts.append(dict(index=idx, issues=str(result["issues"]),
                             **audit(data, result["output"], site, allow_h=True)))
    return dict(kernel_s=sum(times), starts_s=times, attempts=attempts)


def worker(job):
    data = checked(job["source"], job["source_sha"])
    site = tuple(job["site"])
    log = io.StringIO()
    with contextlib.redirect_stdout(log):
        if job["mode"] == "local":
            result = local_run(data, site, job["files"])
        else:
            result = pdbfixer_run(data, site)
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    result["peak_mib"] = peak / (2**20 if sys.platform == "darwin" else 1024)
    result["log"] = log.getvalue()
    print(json.dumps(result, allow_nan=False))


def summarize(rows):
    samples = [r for r in rows if r["round"] > 0]
    keys = [k for k in samples[0] if k.endswith("_s") and k != "starts_s"] + ["peak_mib"]
    stats = {k: median(r[k] for r in samples) for k in keys}
    if "starts_s" in samples[0]:
        stats["starts_s"] = [median(col) for col in zip(*(r["starts_s"] for r in samples), strict=True)]
    return stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["pdbfixer", "local"])
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    directory = args.directory
    if directory.parent != Path("tmp") or not directory.name.startswith("light-time"):
        parser.error("Use a new tmp/light-time* directory")
    plan = list(jobs(args.mode))
    directory.mkdir(exist_ok=False)
    manifest = dict(jobs=plan, threads=THREADS, python=sys.version, platform=sys.platform,
                    warmups=1, repeats=5, search_included=False)
    (directory / "plan.json").write_text(json.dumps(manifest, indent=2))
    rows = {job["label"]: [] for job in plan}
    with (directory / "runs.jsonl").open("x") as stream:
        for n in range(6):
            for job in plan[n:] + plan[:n]:
                payload = json.dumps(job)
                env = {**os.environ, **THREADS}
                t0 = perf_counter()
                raw = subprocess.check_output([sys.executable, __file__, "--worker"],
                                              input=payload, text=True, env=env)
                elapsed = perf_counter()-t0
                row = dict(json.loads(raw), label=job["label"], round=n, process_s=elapsed)
                rows[job["label"]].append(row)
                print(json.dumps(row), file=stream, flush=True)
    summary = {k: summarize(v) for k, v in rows.items()}
    summary["pooled"] = summarize([r for group in rows.values() for r in group])
    (directory / "medians.json").write_text(json.dumps(summary, indent=2))
    print(summary["pooled"])


if __name__ == "__main__":
    if sys.argv[1:] == ["--worker"]:
        worker(json.load(sys.stdin))
    else:
        main()
