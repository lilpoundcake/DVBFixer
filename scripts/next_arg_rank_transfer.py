"""Replay the frozen five-start ARG rule on the ten historical transfer masks."""

import ast
import json
from pathlib import Path
from statistics import median
from unittest.mock import patch

import numpy as np

from scripts import dec22_audit, dec22_summary
from scripts import next_arg_rank as rank
from scripts.dec22_transfer import verify_freeze
from scripts.probe_grid_strict import sha
from scripts.trial_summary import read
from scripts.trial_transfer import EDGES, NAMES, TRAINING, atoms, checked, features, write

ROOT = Path("tmp/next-arg-rank-transfer-01")
OLD = Path("tmp/dec22-transfer-01")
DEV = rank.ROOT


def corrected(entry):
    mapping = entry["corrected"]
    if not mapping or any(not i.isdecimal() or k not in (i, "p" + i) for i, k in mapping.items()):
        raise ValueError("invalid corrected mapping")
    return {i: entry["poses"][mapping[i]] for i in sorted(mapping, key=int)}


def radial_job(entry, planar, weights):
    case = entry["case"]
    poses = corrected(entry)
    source = checked(case["input"], case["source_sha"])
    points = np.array([[pose[n] for n in NAMES] for pose in poses.values()])
    site = tuple(case["targets"][0]["site"])
    scores = (features(points, atoms(source), site) * weights).sum(axis=(1, 2, 3))
    top = list(poses)[int(scores.argmax())]
    if entry["corrected"][top] != planar["index"] or len(poses) != int(planar["corrected_count"]):
        raise ValueError("corrected radial mismatch")
    row = dict(
        case=planar["case"],
        source_sha=planar["source_sha"],
        clear=list(poses),
        scores=scores.tolist(),
        index=top,
    )
    return dict(case=case, poses=poses), row


def selection_code(source):
    return [
        ast.dump(node)
        for node in ast.parse(source).body
        if isinstance(node, ast.FunctionDef) and node.name in {"select", "shortlist"}
    ]


def freeze():
    verify_freeze(OLD)
    dev = json.loads((DEV / "freeze.json").read_bytes())
    rule = json.loads(checked(DEV / "rule.json", dev["rule.json"]))
    frozen = DEV / "frozen_script.py"
    code = {Path(p).name: h for p, h in rule["code"].items()}
    snapshot = checked(frozen, code["next_arg_rank.py"])
    checked(rank.local.__file__, code["dec22_refine.py"])
    if rule["rule"] != rank.RULE or selection_code(snapshot) != selection_code(
        Path(rank.__file__).read_bytes()
    ):
        raise ValueError("changed selection code")
    training = json.loads(checked(TRAINING, rule["inputs"][str(TRAINING)]))
    if training["edges"] != EDGES:
        raise ValueError("changed radial bins")
    weights = np.array(training["weights"])
    panels = json.loads((OLD / "grid.json").read_bytes())
    planar = [r for r in read(OLD / "choices.csv") if r["method"] == "planar"]
    flags = read(OLD / "base/sequence.csv")
    if (
        len(planar) != 10
        or len(panels) != 10
        or {r["source_sha"] for r in planar} != panels.keys()
        or len(flags) != 10
        or {r["case"] for r in flags} != {r["case"] for r in planar}
        or sum(not r["related"] for r in flags) != 5
    ):
        raise ValueError("incomplete transfer panel")
    ROOT.mkdir()
    rank.save(
        "rule.json",
        dict(
            development=rule,
            transfer="corrected only; guarded; all and unflagged",
            flags=flags,
            inputs=json.loads((OLD / "freeze.json").read_bytes()),
            script=sha(Path(__file__).read_bytes()),
        ),
    )
    logs, grid = [], {}
    with patch.object(rank, "ROOT", ROOT):
        for r in planar:
            digest = r["source_sha"]
            job = radial_job(panels[digest], r, weights)
            pick, grid[digest] = rank.select(job)
            logs.append(dict(pick, radial_grid=job[1]))
    rank.save("blind.json", logs)
    rank.save("grid.json", grid)
    write(
        ROOT / "picks.csv",
        [{k: r[k] for k in ("case", "source_sha", "index", "refusal")} for r in logs],
    )
    rank.save("freeze.json", rank.hashes(["rule.json", "grid.json", "blind.json", "picks.csv"]))


def reuse(panel, index, records):
    case = panel["case"]
    source = checked(case["input"], case["source_sha"])
    staged = rank.local.staged_bytes(case, source, panel["poses"][index])
    digest = sha(staged)
    for r in records:
        if (
            r["source_sha"] != case["source_sha"]
            or r["case"] != case["label"]
            or r.get("staged_sha") != digest
            or not r.get("pdb_sha")
        ):
            continue
        folder = OLD / case["label"] / r["index"]
        if (folder / "input.pdb").read_bytes() != staged:
            raise ValueError("changed staged input")
        for ext in ("pdb", "dat"):
            checked(folder / "shared-heavy" / f"prepared.{ext}", r[f"{ext}_sha"])
        dest = ROOT / case["label"] / index
        dest.parent.mkdir(exist_ok=True)
        dest.symlink_to(folder.resolve(), target_is_directory=True)
        return str(folder)
    return None


def replay():
    panels = json.loads((ROOT / "grid.json").read_bytes())
    records = read(OLD / "analytical/paired.csv")
    links = {}
    for panel, i in rank.local.pilot_arg_readback.selections(panels, read(ROOT / "picks.csv")):
        if i:
            links[panel["case"]["label"]] = reuse(panel, i, records)
    rank.save("reuse.json", links)
    rank.evaluate()


def compare():
    panels = json.loads((ROOT / "grid.json").read_bytes())
    old = [r for r in read(OLD / "analytical/paired.csv") if r["method"] == "guarded"]
    for r in old:
        r.update(dec22_audit.verify(OLD, r, panels[r["source_sha"]]["case"]))
        if not all(r[k] for k in ("observed", "observed_edges", "full_edges")):
            raise ValueError("guarded audit failed")
    path = ROOT / "comparison.csv"
    write(path, old + read(ROOT / "readback-wide.csv"))
    rows = read(path)
    flags = json.loads((ROOT / "rule.json").read_bytes())["flags"]
    clean = {r["case"] for r in flags if not r["related"]}
    report = {}
    for label, subset in (("all", rows), ("unflagged", [r for r in rows if r["case"] in clean])):
        stats = dict(dec22_summary.metrics(subset))
        groups = {}
        for method in ("guarded", "rank"):
            group = {r["source_sha"]: r for r in subset if r["method"] == method}
            if len(group) != (10 if label == "all" else 5):
                raise ValueError("incomplete comparison")
            groups[method] = group
            exact = [float(r["exact_rmsd"]) for r in group.values() if r.get("pdb_sha")]
            stats[method].update(
                exact_median=median(exact) if exact else None,
                exact_hits=sum(x <= 1 for x in exact),
                refusals=[r["case"] for r in group.values() if not r.get("pdb_sha")],
            )
        stats["rank_vs_guarded"] = rank.changes(groups["guarded"], groups["rank"])
        report[label] = stats
    rank.save("comparison.json", report)
    print(report)


if __name__ == "__main__":
    with patch.object(rank, "ROOT", ROOT):
        freeze()
        replay()
        compare()
