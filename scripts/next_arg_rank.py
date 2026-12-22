"""Private retrospective ARG ranking. Run with python -m scripts.next_arg_rank."""

import csv
import json
import math
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from statistics import median

from scripts import dec22_audit, dec22_summary
from scripts import dec22_refine as local

ROOT = Path("tmp/next-arg-rank-01")
RULE = """18 corrected ARG masks. Stable descending saved radial score, first five only.
Run unchanged dec22_refine independently per start. Among passes maximize
original radial score minus 4 times sum(after), ties to earlier radial rank.
Refuse if none pass. No rescue after freezing. Compare to corrected radial
and single-start refine by symmetry and exact RMSD; report paired changes
and <=1 A hits with broad, target H and expanded Probe checks."""


def save(name, value):
    with (ROOT / name).open("x") as stream:
        json.dump(value, stream, allow_nan=False, indent=2)


def shortlist(row, poses):
    pairs = list(zip(map(str, row["clear"]), row["scores"], strict=True))
    if len(pairs) != len(poses) or {i for i, _ in pairs} != set(poses):
        raise ValueError("grid mismatch")
    if not all(math.isfinite(s) for _, s in pairs):
        raise ValueError("invalid score")
    pairs.sort(key=lambda pair: -pair[1])
    if not pairs or pairs[0][0] != str(row["index"]):
        raise ValueError("radial mismatch")
    return pairs[:5]


def select(job):
    panel, row = job
    case = panel["case"]
    digest = case["source_sha"]
    if digest != row["source_sha"] or case["label"] != row["case"]:
        raise ValueError("case mismatch")
    blind_case = {k: case[k] for k in ("input", "source_sha", "targets")}
    attempts = []
    for i, score in shortlist(row, panel["poses"]):
        # topology is cached by pathname; never reuse it across starts.
        root = ROOT / digest / i
        (root / "starts").mkdir(parents=True)
        log = dict(index=i, radial=score)
        attempts.append(log)
        try:
            local.refine(blind_case, panel["poses"][i], log, root=root)
        except ValueError as exc:
            if not log.get("issues"):
                raise
            log["refusal"] = str(exc)
            continue
        log["score"] = score - 4 * sum(log["after"])
    best = max((a for a in attempts if "score" in a), key=lambda a: a["score"], default=None)
    index = best["index"] if best else ""
    pick = dict(
        case=row["case"],
        source_sha=digest,
        index=index,
        refusal="" if best else "no passing start",
        attempts=attempts,
    )
    return pick, dict(
        case=case,
        poses={index: best["candidate"]} if best else {},
        first=int(index) if best else None,
        spread=[],
    )


def hashes(names):
    return {name: local.sha((ROOT / name).read_bytes()) for name in names}


def freeze():
    ROOT.mkdir()
    (ROOT / "frozen_script.py").write_bytes(Path(__file__).read_bytes())
    files = json.loads((local.START / "freeze.json").read_bytes())
    for path, digest in files.items():
        if local.sha(Path(path).read_bytes()) != digest:
            raise ValueError("changed radial freeze")
    save(
        "rule.json",
        dict(
            rule=RULE,
            local_rule=local.RULE,
            inputs=files,
            code={p: local.sha(Path(p).read_bytes()) for p in (__file__, local.__file__)},
        ),
    )
    panels = json.loads((local.START / "grid.json").read_bytes())
    rows = json.loads((local.START / "blind.json").read_bytes())
    if len(rows) != 18 or {r["source_sha"] for r in rows} != panels.keys() or len(panels) != 18:
        raise ValueError("incomplete panel")
    grid, logs = {}, []
    with ProcessPoolExecutor(3) as pool:
        for pick, entry in pool.map(select, [(panels[r["source_sha"]], r) for r in rows]):
            logs.append(pick)
            grid[pick["source_sha"]] = entry
            print(pick["case"], pick["index"], flush=True)
    save("blind.json", logs)
    save("grid.json", grid)
    with (ROOT / "picks.csv").open("x") as f:
        writer = csv.DictWriter(f, "case source_sha index refusal".split(), extrasaction="ignore")
        writer.writeheader()
        writer.writerows(logs)
    save("freeze.json", hashes(["rule.json", "blind.json", "grid.json", "picks.csv"]))


def evaluate():
    frozen = json.loads((ROOT / "freeze.json").read_bytes())
    if hashes(frozen) != frozen:
        raise ValueError("changed selection")
    local.pilot_arg_readback.run(ROOT, "rank", ROOT / "picks.csv")
    local.pilot_arg_probe.main(ROOT, local.PROBE, [ROOT / "rank.csv"])
    local.pilot_arg_crosscheck.main(ROOT, local.PROBE)
    dec22_audit.reconcile(ROOT, ["rank"], ROOT / "readback-wide.csv")


def changes(old, new):
    paired = []
    for digest, row in new.items():
        base = old[digest]
        if row["case"] != base["case"]:
            raise ValueError("case mismatch")
        if all(r.get("pdb_sha") and not r["after_failed"] for r in (base, row)):
            paired.append((row["case"], float(row["sym_rmsd"]) - float(base["sym_rmsd"])))
    return dict(
        mutual=len(paired),
        improved=sum(d < 0 for _, d in paired),
        equal=sum(d == 0 for _, d in paired),
        regressions={case: d for case, d in paired if d > 0},
        median_delta=median(d for _, d in paired) if paired else None,
    )


def compare():
    arms = {}
    for name, folder in (("contacts", local.START), ("refine", local.ROOT), ("rank", ROOT)):
        rows = dec22_audit.read(folder / "readback-wide.csv")
        if len(rows) != 18 or any(r["method"] != name for r in rows):
            raise ValueError("unexpected readback")
        arms[name] = {r["source_sha"]: r for r in rows}
        if len(arms[name]) != 18:
            raise ValueError("duplicate case")
    report = dict(dec22_summary.metrics([r for arm in arms.values() for r in arm.values()]))
    for name, arm in arms.items():
        stats = report[name]
        pub = [r for r in arm.values() if r.get("pdb_sha")]
        stats["refused"] = [r["case"] for r in arm.values() if not r.get("pdb_sha")]
        stats["exact_median"] = median(float(r["exact_rmsd"]) for r in pub) if pub else None
        stats["exact_hits"] = sum(float(r["exact_rmsd"]) <= 1 for r in pub)
        if name != "rank":
            stats["rank_vs_this"] = changes(arm, arms["rank"])
    save("comparison.json", report)
    return report


if __name__ == "__main__":
    freeze()
    evaluate()
    compare()
