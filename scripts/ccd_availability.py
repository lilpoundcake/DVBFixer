"""Retrospective ARG coverage diagnostic. Freeze before opening any parents."""

import csv
import itertools
import json
import math
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from scripts import light_arg_seed as seed
from scripts.chemical_reconstruction_geometry_comparison import topology
from scripts.light_arg_seed import light, panel, staged_bytes, validate_frame

ROOT = Path("tmp/ccd-availability-01")
OLD = (Path("tmp/light-seed-history-01"), Path("tmp/light-seed-01"))
RULE = """34 old ARG masks only. Grid and optimizer as light_arg_seed, all 81.
Raw and refined heavy audit + CD plane <=0.4 A + images >0. Refined acceptance
also requires original solver/rounded/H tests. Direct six-atom <=1 A symmetric
(NH exchange) and exact. Initial order (overlap,index), final accepted order
(after,initial order). No preparation or Probe; coverage only."""


def save(path, data):
    path.write_text(json.dumps(data, allow_nan=False, separators=(",", ":")) + "\n")
    return panel.sha(path.read_bytes())


def archive(root, name):
    hashes = json.loads((root / "freeze.json").read_bytes())
    return json.loads(panel.checked(root / name, hashes[name]))


def masks():
    cases = {}
    for root, size in zip(OLD, (28, 6), strict=True):
        grid = archive(root, "grid.json")
        if len(grid) != size or cases.keys() & grid.keys():
            raise ValueError("coverage")
        for d, entry in grid.items():
            case = entry["case"]
            (target,) = case["targets"]
            if (
                case["source_sha"] != d
                or target["res"] != "ARG"
                or sorted(target["names"]) != light.NAMES
            ):
                raise ValueError("identity")
            cases[d] = case
    return cases


def run(case):
    d = case["source_sha"]
    source = panel.checked(case["input"], d)
    validate_frame(source)
    site = tuple(case["targets"][0]["site"])
    mask = {(*site, n) for n in light.NAMES}
    data = staged_bytes(case, source, seed.seed(source, site))
    frame, cuts, fixed, _, atoms = light.environment(data, site)
    phase = seed.angles(frame | {"N": atoms["N"].position})
    transform, score, _ = light.objective(frame, cuts, fixed)
    rows = []
    with TemporaryDirectory(dir=ROOT) as folder:
        for i, chi in enumerate(itertools.product((-60, 60, 180), repeat=4)):
            p = transform(np.r_[np.deg2rad(chi - phase), np.zeros(6)])[0]
            pose = dict(zip(light.NAMES, p[:6].round(3).tolist(), strict=True))
            start = dict(
                index=str(i), chi=chi, initial_overlap=score(p, np.zeros(10))[0], radial=0.0
            )
            path = Path(folder) / f"{i}.pdb"
            raw = staged_bytes(case, source, pose)
            path.write_bytes(raw)
            issues = panel.audit(str(path), "ARG", "ARG", site, pose)
            plane = panel.offset(pose)
            if plane > 0.4:
                issues.append("plane")
            gap = panel.image_gap(source, raw, mask)
            if not gap > 0:
                issues.append("images")
            fit = panel.step(case, source, start, path)
            topology.cache_clear()
            path.unlink()
            rows.append(
                dict(
                    raw=pose,
                    issues=issues,
                    plane=plane,
                    gap="inf" if math.isinf(gap) else gap,
                    fit=fit,
                )
            )
    return d, save(ROOT / f"{d}.json", rows)


def freeze():
    cases = masks()
    ROOT.mkdir()
    jobs = [{k: c[k] for k in ("input", "source_sha", "targets")} for c in cases.values()]
    plan = save(
        ROOT / "plan.json",
        dict(
            rule=RULE,
            jobs=jobs,
            code={
                m.__name__: panel.sha(Path(m.__file__).read_bytes()) for m in (seed, light, panel)
            },
        ),
    )
    with ProcessPoolExecutor(max_workers=7) as pool:
        files = dict(pool.map(run, jobs))
    print(save(ROOT / "freeze.json", dict(plan=plan, files=files)))


def verified(pin):
    manifest = json.loads(panel.checked(ROOT / "freeze.json", pin))
    plan = json.loads(panel.checked(ROOT / "plan.json", manifest["plan"]))
    cases = masks()
    if (
        plan["rule"] != RULE
        or manifest["files"].keys() != cases.keys()
        or plan["jobs"]
        != [{k: c[k] for k in ("input", "source_sha", "targets")} for c in cases.values()]
    ):
        raise ValueError("plan mismatch")
    runs = {}
    differences = []
    for root in OLD:
        for log in archive(root, "trace.json"):
            d = log["source_sha"]
            rows = json.loads(panel.checked(ROOT / f"{d}.json", manifest["files"][d]))
            if (
                d in runs
                or cases[d]["label"] != log["case"]
                or [r["fit"]["index"] for r in rows] != list(map(str, range(81)))
            ):
                raise ValueError("grid mismatch")
            rows.sort(key=lambda r: r["fit"]["initial_overlap"])
            for row, old in zip(rows[:5], log["attempts"], strict=True):
                fit = row["fit"]
                changed = sorted(k for k in fit.keys() | old.keys() if fit.get(k) != old.get(k))
                if changed:
                    differences.append(dict(case=log["case"], index=old["index"], fields=changed))
            best = min(
                (r["fit"] for r in rows[:5] if not r["fit"]["issues"]),
                key=lambda f: f["after"],
                default={},
            )
            if best.get("index", "") != log["index"]:
                raise ValueError("winner mismatch")
            runs[d] = (cases[d], log, rows)
    if runs.keys() != cases.keys():
        raise ValueError("incomplete replay")
    save(ROOT / "replay.json", dict(pin=pin, attempts=5 * len(runs), differences=differences))
    if differences:
        raise ValueError("see replay.json")
    return runs


def distances(pose, parent):
    def rms(mapping):
        return math.sqrt(
            sum(math.dist(pose[n], parent[mapping.get(n, n)]) ** 2 for n in light.NAMES)
            / len(light.NAMES)
        )

    exact = rms({})
    return exact, min(exact, rms({"NH1": "NH2", "NH2": "NH1"}))


def measure(case, log, rows):
    atoms = panel.inventory(panel.checked(case["parent"], case["parent_sha"]))
    site = tuple(case["targets"][0]["site"])
    parent = {n: panel.xyz(atoms[*site, n]) for n in light.NAMES}
    accepted = sorted((r["fit"] for r in rows if not r["fit"]["issues"]), key=lambda f: f["after"])
    final = {f["index"]: j for j, f in enumerate(accepted, 1)}
    for rank, row in enumerate(rows, 1):
        fit = row["fit"]
        i = fit["index"]
        raw_exact, raw = distances(row["raw"], parent)
        exact, sym = distances(fit["candidate"], parent)
        yield dict(
            panel=log["panel"],
            case=log["case"],
            index=i,
            initial=rank,
            final=final.get(i, ""),
            old=i == log["index"],
            raw=raw,
            raw_exact=raw_exact,
            raw_fail=";".join(row["issues"]),
            fit=sym,
            fit_exact=exact,
            fit_fail=";".join(fit["issues"]),
            raw_gap=row["gap"],
            fit_gap=fit["gap_A"],
            initial_overlap=fit["initial_overlap"],
            after=fit["after"],
        )


def passes(r, stage, gate, exact=False):
    issues = set(filter(None, r[stage + "_fail"].split(";")))
    if gate != "all":
        issues -= {"solver", "worse", "H shift"}
    if gate == "geometry":
        issues.discard("images")
    return (gate == "none" or not issues) and r[stage + ("_exact" if exact else "")] <= 1


def summarize(rows):
    out = {k: rows[0][k] for k in ("panel", "case")}
    for stage in ("raw", "fit"):
        out[stage + "_min"] = min(r[stage] for r in rows)
        for gate in ("none", "geometry", "heavy", "all"):
            out[stage + "_" + gate] = sum(passes(r, stage, gate) for r in rows)
        valid = [r for r in rows if not r[stage + "_fail"]]
        hits = [r for r in valid if r[stage] <= 1]
        out[stage + "_valid"] = len(valid)
        out[stage + "_valid_min"] = min((r[stage] for r in valid), default="")
        out[stage + "_exact_hits"] = sum(r[stage + "_exact"] <= 1 for r in valid)
        out[stage + "_first"] = min((r["initial"] for r in hits), default="")
        out[stage + "_five"] = sum(r["initial"] <= 5 for r in hits)
    out["first_final"] = min((r["final"] for r in hits), default="")
    out["old_hit"] = any(r["old"] for r in hits)
    out["all_winner_hit"] = out["first_final"] == 1
    out["loss"] = next(
        (
            name
            for key, name in (
                ("fit_none", "outside"),
                ("fit_geometry", "geometry"),
                ("fit_heavy", "images"),
                ("fit_all", "solver/H"),
                ("fit_five", "shortlist"),
                ("old_hit", "selection"),
            )
            if not out[key]
        ),
        "hit",
    )
    return out


def table(name, rows):
    with (ROOT / name).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        for row in rows:
            writer.writerow({k: round(v, 7) if isinstance(v, float) else v for k, v in row.items()})


def report(pin):
    runs = verified(pin)
    groups = [list(measure(*run)) for run in runs.values()]
    archived = {r["case"]: r for root in OLD for r in panel.read(root / "reconciled.csv")}
    errors = []
    for group in groups:
        old = archived[group[0]["case"]]
        for r in group:
            if r["old"]:
                errors.append(
                    max(
                        abs(r[k] - float(old[v]))
                        for k, v in (("fit", "sym_rmsd"), ("fit_exact", "exact_rmsd"))
                    )
                )
    save(ROOT / "rmsd-check.json", dict(winners=len(errors), max_abs_A=max(errors)))
    table("poses.csv", [r for group in groups for r in group])
    table("masks.csv", [summarize(group) for group in groups])
    summary = []
    for label in ("all", "development", "transfer", "six"):
        selected = [g for g in groups if label in ("all", g[0]["panel"])]
        for stage in ("raw", "fit"):
            for gate in ("none", "geometry", "heavy", "all"):
                hits = [[r for r in g if passes(r, stage, gate)] for g in selected]
                summary.append(
                    dict(
                        panel=label,
                        n=len(selected),
                        stage=stage,
                        gate=gate,
                        poses=sum(map(len, hits)),
                        exact=sum(any(passes(r, stage, gate, True) for r in g) for g in selected),
                        **{
                            f"top{k}": sum(any(r["initial"] <= k for r in h) for h in hits)
                            for k in (1, 5, 10, 20, 40, 81)
                        },
                    )
                )
    table("coverage.csv", summary)
    ranks = []
    for k in (1, 5, 10, 20, 40, 81):
        short = [[r for r in group[:k] if r["final"]] for group in groups]
        picks = [min(g, key=lambda r: r["final"]) for g in short if g]
        ranks.append(
            dict(
                k=k,
                accepted_masks=len(picks),
                initial_top_k=sum(any(r["fit"] <= 1 for r in g) for g in short),
                winner_from_k=sum(r["fit"] <= 1 for r in picks),
                exact_winner_from_k=sum(r["fit_exact"] <= 1 for r in picks),
                final_top_k=sum(
                    any(r["final"] and r["final"] <= k and r["fit"] <= 1 for r in g) for g in groups
                ),
            )
        )
    table("ranks.csv", ranks)


if __name__ == "__main__":
    {"freeze": freeze, "verify": verified, "report": report}[sys.argv[1]](*sys.argv[2:])
