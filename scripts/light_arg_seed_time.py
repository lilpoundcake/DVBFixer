"""Time the complete CCD search on six masked inputs. Run from repository root."""

import contextlib
import csv
import io
import json
import os
import resource
import subprocess
import sys
from collections import Counter
from pathlib import Path
from time import perf_counter

from scripts.light_arg_time import THREADS, audit, checked, digest, jobs, summarize

ROOT = Path("tmp/light-time-01")


def worker(job):
    source = checked(job["source"], job["source_sha"])
    site = tuple(job["site"])
    folder = Path(job["folder"])
    if folder.exists() or folder.is_symlink():
        raise FileExistsError(folder)
    log = io.StringIO()
    with contextlib.redirect_stdout(log):
        from scripts.light_arg_seed import search

        t0 = perf_counter()
        attempts, best, output = search(source, site, folder)
        elapsed = perf_counter() - t0
        if len(attempts) != 5 or len({a["index"] for a in attempts}) != 5:
            raise ValueError("Expected five distinct refinements")
        accepted = [a for a in attempts if not a["issues"]]
        if best is not min(accepted, key=lambda a: a["after"], default=None):
            raise ValueError("Inconsistent winner")
        if (best is None) != (output is None):
            raise ValueError("Inconsistent refusal")
        result = dict(bytes_s=elapsed, refusal="all refused", output_sha=None, winner=None)
        if best is not None:
            result.update(audit(source, output, site))
            if result["output_sha"] != best["output_sha"]:
                raise ValueError("Winner SHA mismatch")
            result.update(winner=best["index"], refusal="")
        result["attempts"] = [
            {k: a[k] for k in ("index", "chi", "issues", "output_sha", "after")} for a in attempts
        ]
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    result["peak_mib"] = peak / (2**20 if sys.platform == "darwin" else 1024)
    result["log"] = log.getvalue()
    print(json.dumps(result, allow_nan=False))


def benchmark(root):
    previous = json.loads((ROOT / "plan.json").read_bytes())
    plan = [
        {k: job[k] for k in ("label", "source_sha", "site", "source")} for job in jobs("pdbfixer")
    ]
    manifest = dict(
        threads=THREADS, python=sys.version, platform=sys.platform, warmups=1, repeats=5
    )
    if any(previous[k] != v for k, v in manifest.items()):
        raise ValueError("Baseline configuration mismatch")
    for old, new in zip(previous["jobs"], plan, strict=True):
        if any(old[k] != v for k, v in new.items()):
            raise ValueError("Baseline mask mismatch")
    scripts = ["light_arg_seed", "light_arg", "light_arg_panel", "light_arg_time"]

    def hashes():
        return {s: digest(Path(f"scripts/{s}.py").read_bytes()) for s in scripts}

    manifest.update(
        mode="ccd81",
        poses=81,
        refine=5,
        scripts=hashes(),
        jobs=[{k: v for k, v in j.items() if k != "source"} for j in plan],
    )
    root.mkdir()
    (root / "plan.json").write_text(json.dumps(manifest, indent=2))
    with (root / "runs.jsonl").open("x") as stream:
        for n in range(6):
            for job in plan[n:] + plan[:n]:
                folder = root / f"{n}-{job['source_sha']}"
                payload = json.dumps(dict(job, folder=str(folder)))
                env = {**os.environ, **THREADS}
                t0 = perf_counter()
                raw = subprocess.check_output(
                    [sys.executable, __file__, "--worker"], input=payload, text=True, env=env
                )
                elapsed = perf_counter() - t0
                row = dict(
                    json.loads(raw),
                    label=job["label"],
                    source_sha=job["source_sha"],
                    round=n,
                    process_s=elapsed,
                )
                print(json.dumps(row, allow_nan=False), file=stream, flush=True)
    if hashes() != manifest["scripts"]:
        raise ValueError("Code changed during benchmark")


def baselines():
    """Rebuild the two cold-process controls from their individual measurements."""
    for mode, folder in (("pdbfixer", ROOT), ("local", ROOT.parent / "light-time-local-01")):
        plan = json.loads((folder / "plan.json").read_bytes())
        raw = [json.loads(line) for line in (folder / "runs.jsonl").read_text().splitlines()]
        if len(raw) != 36 or len(plan["jobs"]) != 6 or plan["threads"] != THREADS:
            raise ValueError("Incomplete or mismatched timing plan")
        groups = {}
        for job in plan["jobs"]:
            label = job["label"]
            rows = [r for r in raw if r["label"] == label]
            if job["mode"] != mode or [r["round"] for r in rows] != list(range(6)):
                raise ValueError("Unmatched timing records")
            groups[label] = (job, rows[1:])
        for label in [*groups, "pooled"]:
            single = label != "pooled"
            subset = [groups[label]] if single else groups.values()
            rows = [r for _, group in subset for r in group]
            stats = summarize(rows)
            signatures = {}
            for r in rows:
                if mode == "local":
                    ids = [f[0] for f in groups[r["label"]][0]["files"]]
                    if len(ids) != 5 or ids != [a["index"] for a in r["attempts"]]:
                        raise ValueError("Changed starts")
                    signature = digest("".join(a["output_sha"] for a in r["attempts"]).encode())
                else:
                    signature = r["output_sha"]
                signatures.setdefault(r["label"], set()).add(signature)
            stable = sum(len(v) == 1 for v in signatures.values())
            if mode == "local":
                flagged = sum(a["issues"] != "[]" for r in rows for a in r["attempts"])
                reason = "issues"
            else:
                flagged = sum("exhausted" in r["log"] for r in rows)
                reason = "seeds_exhausted"
            yield dict(
                mask=label,
                mode=mode,
                runs=str(len(rows)),
                source_sha256=groups[label][0]["source_sha"] if single else "",
                bytes_ms=round(1000 * stats["kernel_s" if mode == "local" else "bytes_s"], 3),
                wall_ms=round(1000 * stats["process_s"], 3),
                peak_rss_mib=round(stats["peak_mib"], 3),
                process_failures=0,
                flagged_outputs=flagged,
                outputs=len(rows) * (5 if mode == "local" else 1),
                reasons=f"{reason}:{flagged}" if flagged else "",
                stable_masks=stable,
                masks=len(signatures),
                output_or_vector_sha256=next(iter(signatures[label])) if single and stable else "",
            )


def report(root):
    plan = json.loads((root / "plan.json").read_bytes())
    raw = [json.loads(line) for line in (root / "runs.jsonl").read_text().splitlines()]
    groups = {}
    for job in plan["jobs"]:
        rows = [r for r in raw if r["label"] == job["label"]]
        if [r["round"] for r in rows] != list(range(6)) or any(
            r["source_sha"] != job["source_sha"]
            or r["process_s"] < r["bytes_s"]
            or r["peak_mib"] <= 0
            for r in rows
        ):
            raise ValueError(job["label"])
        groups[job["label"]] = rows[1:]
    if len(raw) != 36 or len(groups) != 6:
        raise ValueError("Incomplete panel")
    columns = (
        "mask",
        "mode",
        "runs",
        "source_sha256",
        "bytes_ms",
        "wall_ms",
        "peak_rss_mib",
        "process_failures",
        "flagged_outputs",
        "outputs",
        "reasons",
        "stable_masks",
        "masks",
        "output_or_vector_sha256",
    )
    table = list(baselines())
    for mode in ("pdbfixer", "local"):
        expected = {(label, rows[0]["source_sha"], "5") for label, rows in groups.items()}
        found = {(r["mask"], r["source_sha256"], r["runs"]) for r in table if r["mode"] == mode}
        if found != expected | {("pooled", "", "30")}:
            raise ValueError("Unmatched baseline")
    medians = {}
    for label in [*groups, "pooled"]:
        subset = groups if label == "pooled" else {label: groups[label]}
        rows = [r for group in subset.values() for r in group]
        stats = summarize(rows)
        medians[label] = stats
        attempts = [a for r in rows for a in r["attempts"]]
        reasons = Counter(issue for a in attempts for issue in a["issues"])
        stable = sum(
            len({r["output_sha"] for r in group}) == 1 and group[0]["output_sha"] is not None
            for group in subset.values()
        )
        decisions = {
            name: {
                (
                    r["winner"],
                    tuple((a["index"], a["output_sha"], tuple(a["issues"])) for a in r["attempts"]),
                )
                for r in group
            }
            for name, group in subset.items()
        }
        single = len(subset) == 1
        table.append(
            dict(
                mask=label,
                mode="ccd81",
                runs=len(rows),
                source_sha256=rows[0]["source_sha"] if single else "",
                bytes_ms=round(1000 * stats["bytes_s"], 3),
                wall_ms=round(1000 * stats["process_s"], 3),
                peak_rss_mib=round(stats["peak_mib"], 3),
                process_failures=0,
                flagged_outputs=sum(bool(a["issues"]) for a in attempts),
                outputs=len(attempts),
                reasons=";".join(f"{key}:{n}" for key, n in sorted(reasons.items())),
                stable_masks=stable,
                masks=len(subset),
                output_or_vector_sha256=rows[0]["output_sha"] if single and stable else "",
                search_refusals=sum(bool(r["refusal"]) for r in rows),
                stable_traces=sum(len(values) == 1 for values in decisions.values()),
                winner_ids=";".join(sorted({r["winner"] for r in rows if r["winner"]}))
                if single
                else "",
            )
        )
    with (root / "comparison.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=[*columns, "search_refusals", "stable_traces", "winner_ids"]
        )
        writer.writeheader()
        writer.writerows(table)
    with (root / "medians.json").open("x") as stream:
        json.dump(medians, stream, indent=2)
    print(medians["pooled"])


if __name__ == "__main__":
    if sys.argv[1:] == ["--worker"]:
        worker(json.load(sys.stdin))
    else:
        root = ROOT / (sys.argv[1] if len(sys.argv) > 1 else "ccd81")
        if root.parent != ROOT or not root.name.startswith("ccd81"):
            raise ValueError("Use a new ccd81* directory name")
        if sys.argv[2:] != ["--report-only"]:
            benchmark(root)
        report(root)
