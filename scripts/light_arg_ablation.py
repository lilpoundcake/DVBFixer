"""Reused ARG panels only. Run freeze, then replay, then report."""

import json
import shutil
import sys
from pathlib import Path
from statistics import median
from unittest.mock import patch

import numpy as np
from scipy.optimize import minimize

from scripts import joint_arg_fit as joint
from scripts.joint_arg_report import collect, verify_pick
from scripts.joint_arg_starts import PROBE
from scripts.joint_fit_transfer import corrected_rows
from scripts.trial_arg_combined import checked
from scripts.trial_transfer import write

FIRST = Path("tmp/light-ablation-01")
ROOT = FIRST
PANELS = {
    "six": (Path("tmp/joint-arg-fit-01"), 6),
    "transfer": (Path("tmp/joint-fit-transfer-01"), 10),
    "development": (Path("tmp/joint-fit-dev-01"), 18),
}


def load(path):
    return json.loads(path.read_bytes())


def constrained(fun, zero, *, bounds, **kwargs):
    if len(bounds) != 16 or zero.shape != (16,) or np.any(zero):
        raise ValueError("unexpected joint parameterization")
    return minimize(fun, zero, bounds=[*bounds[:4], *([(0, 0)] * 12)], **kwargs)


def verify(root):
    for name, digest in load(root / "freeze.json").items():
        checked(root / name, digest)
    rule = load(root / "rule.json")
    for name, digest in rule["hashes"].items():
        checked(name, digest)
    return rule


def paired(panel):
    old, count = PANELS[panel]
    root = ROOT / panel
    before, after = verify(old), verify(root)
    if any(before[k] != after[k] for k in ("panel", "hashes", "weights")):
        raise ValueError("environment changed")
    ref, new = (load(p / "trace.json") for p in (old, root))
    if len(ref) != count or len({r["source_sha"] for r in ref}) != count:
        raise ValueError("panel size")
    for a, b in zip(ref, new, strict=True):
        if any(a[k] != b[k] for k in ("source_sha", "case")):
            raise ValueError("mask mismatch")
        verify_pick(a, a)
        verify_pick(a, b)
        for x, y in zip(a["attempts"], b["attempts"], strict=True):
            staged = Path("starts") / a["source_sha"] / f"{x['index']}.pdb"
            checked(root / staged, joint.local.sha((old / staged).read_bytes()))
            if x["before"] != y["before"] or x["radial"] != y["radial"]:
                raise ValueError("start drift")
            if y["degrees"][4:] != [0] * 12 or y["shift_A"]:
                raise ValueError("H drift")
        yield a, b


def freeze():
    protocol = ROOT / "protocol.md"
    files = [protocol, PROBE]
    for panel, (old, _) in PANELS.items():
        rule = verify(old)
        if rule["rule"] != joint.RULE:
            raise ValueError("unexpected joint rule")
        override = joint.RULE + "\nOverride:\n" + protocol.read_text()
        if not (ROOT / panel / "freeze.json").exists():
            with (
                patch.object(joint, "minimize", constrained),
                patch.object(joint, "RULE", override),
                patch.object(joint, "read", corrected_rows if panel == "transfer" else joint.read),
            ):
                joint.freeze(Path(rule["panel"]), ROOT / panel)
        if verify(ROOT / panel)["rule"] != override:
            raise ValueError("protocol changed")
        list(paired(panel))
        files.extend(p / "freeze.json" for p in (old, ROOT / panel))
    joint.save(ROOT / "sealed.json", {str(p): joint.local.sha(p.read_bytes()) for p in files})


def check_seal():
    frozen = load(ROOT / "sealed.json")
    for panel in PANELS:
        checked(ROOT / panel / "freeze.json", frozen[str(FIRST / panel / "freeze.json")])
    for name, digest in frozen.items():
        checked(name, digest)


def replay():
    check_seal()
    for panel, (old, _) in PANELS.items():
        root = ROOT / panel
        list(paired(panel))
        original = Path(verify(root)["panel"])
        archives = [original, old]
        if panel == "six":
            archives.append(Path("tmp/joint-starts-01"))
        else:
            archives.append(Path("tmp/next-arg-rank" + ("-transfer" if panel == "transfer" else "") + "-01"))
        if ROOT != FIRST:
            archives.append(FIRST / panel)
        reused = {}
        for d, entry in load(root / "grid.json").items():
            case = entry["case"]
            source = checked(case["input"], d)
            for index, pose in entry["poses"].items():
                digest = joint.local.sha(joint.local.staged_bytes(case, source, pose))
                for archive in archives:
                    for p in sorted((archive / case["label"]).glob("*/input.pdb")):
                        if joint.local.sha(p.read_bytes()) != digest:
                            continue
                        if not (p.parent / "shared-heavy/prepared.pdb").exists():
                            continue
                        joint.environment(p.parent, case, source, pose)
                        # The original archive is copied by joint.replay itself.
                        if archive != original:
                            shutil.copytree(p.parent, root / case["label"] / index)
                        reused[d] = dict(path=str(p), staged_sha=digest)
                        break
                    if d in reused:
                        break
        joint.save(root / "cache.json", reused)
        joint.replay(root, PROBE)
        for d, path in load(root / "reuse.json").items():
            if reused[d]["path"] != path:
                raise ValueError("unexpected archive match")
        for r in load(root / "results.json"):
            if r.get("pdb_sha") and r["after_sha"] != r["optimized_sha"]:
                raise ValueError("analytical H mismatch")
        print(panel, "replayed; reused", len(reused), flush=True)


def metrics(r, prefix):
    if not r.get("pdb_sha"):
        return dict(quality=0, sym_hit=0, exact_hit=0, wide=None)
    if prefix == "opt":
        quality = int(r["opt_quality"])
    else:
        site = "after_site" if prefix else "before_site"
        quality = int(
            not r[prefix + "failed"] and r[site] == "1" and int(r[prefix + "wide"]) == 0
        )
    return dict(
        quality=quality,
        sym_hit=int(quality and float(r["sym_rmsd"]) <= 1),
        exact_hit=int(quality and float(r["exact_rmsd"]) <= 1),
        wide=int(r["opt_wide" if prefix == "opt" else prefix + "wide"]),
    )


def report():
    check_seal()
    cases, attempts, scores = [], [], []
    for panel, (old, _) in PANELS.items():
        root = ROOT / panel
        cache = load(root / "cache.json")
        previous, current = (
            {r["source_sha"]: r for r in collect(panel, folder)} for folder in (old, root)
        )
        for a, b in paired(panel):
            d = a["source_sha"]
            free, fixed = previous[d], current[d]
            if d in cache and cache[d]["staged_sha"] != fixed["staged_sha"]:
                raise ValueError("reuse mismatch")
            if metrics(fixed, "after_") != metrics(fixed, "opt"):
                raise ValueError("repeat drift")
            info = dict(panel=panel, case=a["case"])
            row = dict(
                **info, fixed=b["index"], free=a["index"], switch=int(a["index"] != b["index"]),
                reused=int(d in cache and not Path(cache[d]["path"]).is_relative_to(FIRST)),
            )
            for arm, r, prefix in (
                ("fixed_prepared", fixed, ""),
                ("fixed", fixed, "after_"),
                ("free_analytical", free, "after_"),
                ("free_optimized", free, "opt"),
            ):
                values = metrics(r, prefix)
                scores.append(dict(**info, arm=arm, sym=r.get("sym_rmsd"), **values))
                if arm != "fixed_prepared":
                    row.update({arm + "_" + k: v for k, v in values.items()})
            for arm, r in (("fixed", fixed), ("free", free)):
                for k in ("sym_rmsd", "exact_rmsd"):
                    row[arm + "_" + k] = r.get(k)
            cases.append(row)
            for x, y in zip(a["attempts"], b["attempts"], strict=True):
                attempts.append(dict(
                    **info, index=x["index"], radial=x["radial"],
                    fixed_selected=int(y["index"] == b["index"]),
                    free_selected=int(x["index"] == a["index"]),
                    fixed_score=y.get("score"), free_score=x.get("score"),
                    fixed_issues=";".join(y["issues"]), free_issues=";".join(x["issues"]),
                    fixed_obj=y["after"], free_obj=x["after"],
                ))
    summary = []
    for panel in [*PANELS, "all"]:
        subset = [r for r in scores if panel in ("all", r["panel"])]
        for arm in dict.fromkeys(r["arm"] for r in subset):
            rows = [r for r in subset if r["arm"] == arm]
            summary.append(dict(
                panel=panel, arm=arm, n=len(rows),
                quality=sum(r["quality"] for r in rows),
                sym_hits=sum(r["sym_hit"] for r in rows),
                exact_hits=sum(r["exact_hit"] for r in rows),
                pairs=sum(r["wide"] or 0 for r in rows),
                median_sym=median(float(r["sym"]) for r in rows if r["sym"]),
            ))
    write(ROOT / "cases.csv", cases)
    write(ROOT / "starts.csv", attempts)
    switches = []
    for r in cases:
        if not r["switch"]:
            continue
        starts = {s["index"]: s for s in attempts if s["case"] == r["case"]}
        f, h = starts[r["fixed"]], starts[r["free"]]
        switches.append(dict(
            panel=r["panel"], case=r["case"], fixed=r["fixed"], free=r["free"],
            fixed_score_fixed=f["fixed_score"], fixed_score_free=h["fixed_score"],
            free_score_fixed=f["free_score"], free_score_free=h["free_score"],
            fixed_rejects_free=h["fixed_issues"], free_rejects_fixed=f["free_issues"],
            fixed_sym=r["fixed_sym_rmsd"], free_sym=r["free_sym_rmsd"],
            fixed_hit=r["fixed_sym_hit"], free_hit=r["free_optimized_sym_hit"],
        ))
    write(ROOT / "switches.csv", switches)
    write(ROOT / "summary.csv", summary)


def reuse():
    ROOT.mkdir()
    for name in ("sealed.json", "protocol.md"):
        shutil.copyfile(FIRST / name, ROOT / name)
    for panel in PANELS:
        source = FIRST / panel
        out = ROOT / panel
        out.mkdir()
        for name in ["freeze.json", *load(source / "freeze.json")]:
            shutil.copyfile(source / name, out / name)
        shutil.copytree(source / "starts", out / "starts")
    replay()
    report()


if __name__ == "__main__":
    if sys.argv[1] == "reuse":
        ROOT = Path("tmp/light-ablation-02")
    {"freeze": freeze, "replay": replay, "report": report, "reuse": reuse}[sys.argv[1]]()
