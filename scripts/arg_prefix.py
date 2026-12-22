"""Live historical ARG experiment with distinct initial chi1-3 triples."""

import csv
import json
import sys
from pathlib import Path
from types import FunctionType

from scripts import arg_medoid as archive
from scripts import ten_combined
from scripts.ccd_pairs import broad, hit, quality
from scripts.contact_fast import weights
from scripts.shortlist_trial import old
from scripts.ten_bench import sha

ARMS = ("ten", "distinct", "bounded")
PIN = "6f7e1702bd2135ccf92c01bf98dbfdafe12355846eb1fab5aeb23b03fe24cb1f"
RULE = """34 historical masks. Fresh masked CCD81 grid, first ten clear vs
first representative per chi1-3 triple, primary across all clear and secondary
within first fifteen clear. Fill shortages in steric order; return selected
set in original order. Min 15 clear. Freeze lists before refinement. Same
ten_combined solver, failed fits consume budget, stable max refined_bonus.
Verify all attempts and seal before parent readback. Primary endpoint:
number of masks with any admissible symmetric RMSD <=1 A; report selected
hits, exact, torsion coverage, changes, downstream unknowns and regressions.
No retuning or new H preparation. Retrospective only."""


def select(clear, arm):
    if (
        arm not in ARMS
        or len(clear) < 15
        or len(set(clear)) != len(clear)
        or not all(0 <= i < 81 for i in clear)
    ):
        raise ValueError("invalid screened grid")
    if arm == "ten":
        return clear[:10]
    reps = {}
    for i in clear[:15] if arm == "bounded" else clear:
        reps.setdefault(i // 3, i)
    chosen = set(list(dict.fromkeys([*reps.values(), *clear]))[:10])
    return [i for i in clear if i in chosen]


def seal(root, *names):
    return sha(b"".join((root / name).read_bytes() for name in ("plan.json", "lists.csv", *names)))


def freeze(root):
    root.mkdir()
    plan = dict(
        rule=RULE, script=sha(Path(__file__).read_bytes()), reference=PIN, training=old.TRAIN_SHA
    )
    (root / "plan.json").write_text(json.dumps(plan, indent=2))
    rows = []
    for case, data, site in old.masks():
        grid = old.pool(
            data, site, dict(source_sha=case["source_sha"], targets=case["targets"]), weights()
        )
        ordered = sorted(grid, key=lambda r: (r["initial"], int(r["index"])))
        clear = [int(r["index"]) for r in ordered if r["clear"]]
        for arm in ARMS:
            for pos, i in enumerate(select(clear, arm), 1):
                rows.append(
                    dict(
                        source_sha=case["source_sha"],
                        arm=arm,
                        position=pos,
                        index=i,
                        clear_rank=clear.index(i) + 1,
                        triplet=i // 3,
                        initial=grid[i]["initial"],
                    )
                )
    if len(rows) != 1020 or len({r["source_sha"] for r in rows}) != 34:
        raise ValueError("mask coverage")
    archive.write(root / "lists.csv", rows)
    print(seal(root))


def search(data, site, arm):
    # Capture sorted grid IDs for the nested screen. Bind only this invocation.
    ids = []

    def order(grid):
        ordered = sorted(grid)
        ids.extend(r[1] for r in ordered)
        return ordered

    def choose(clear):
        indices = list(clear)
        selected = select([ids[j] for j in indices], arm)
        return [ids.index(i) for i in selected]

    fn = ten_combined.search
    run = FunctionType(fn.__code__, fn.__globals__ | dict(sorted=order, first_ten=choose))
    return run(data, site)


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def live(root):
    refs = old.checked(Path("docs/research/arg-budget-attempts-2026-12-22.csv"), PIN)
    expected = {
        (r["source_sha"], r["index"]): r for r in csv.DictReader(refs.decode().splitlines())
    }
    lists = read(root / "lists.csv")
    control = {
        r["source_sha"]: r
        for r in archive.read("ten-runs")
        if r["arm"] == "combined" and r["rep"] == "1" and r["position"] != "0"
    }
    rows = []
    for case, data, site in old.masks():
        d = case["source_sha"]
        for arm in ARMS:
            fits, best, output = search(data, site, arm)
            subset = [r for r in lists if r["source_sha"] == d and r["arm"] == arm]
            digest = sha(json.dumps(fits, sort_keys=True, allow_nan=False).encode())
            if arm == "ten" and digest != control.pop(d)["trace"]:
                raise ValueError("control drift")
            for r, f in zip(subset, fits, strict=True):
                ref = expected[d, r["index"]]
                if (
                    f["index"],
                    f["output_sha"],
                    str(f.get("score", "")),
                    ";".join(f["issues"]),
                    r["clear_rank"],
                ) != tuple(ref[k] for k in ("index", "staged_sha", "score", "issues", "position")):
                    raise ValueError("fit drift")
                if best is f and sha(output) != ref["staged_sha"]:
                    raise ValueError("output drift")
                rows.append(
                    dict(
                        **r,
                        staged_sha=f["output_sha"],
                        issues=ref["issues"],
                        score=ref["score"],
                        winner=int(best is f),
                    )
                )
    if control or len(rows) != 1020:
        raise ValueError("coverage")
    archive.write(root / "attempts.csv", rows)
    print(seal(root, "attempts.csv"))


def report(root):
    from scripts.arg_chi_audit import ANCHORS, metrics
    from scripts.ccd_availability import distances
    from scripts.shortlist_trial import FIT, FIT_SHA

    evidence = {
        (r["source_sha"], r["index"], r["staged_sha"]): r for r in archive.read("shortlist-all")
    }
    attempts = read(root / "attempts.csv")
    files = json.loads(old.checked(FIT / "freeze.json", FIT_SHA))["files"]
    results = []
    for case, data, site in old.masks():
        d = case["source_sha"]
        grid = json.loads(old.checked(FIT / f"{d}.json", files.pop(d)))
        parent = old.panel.inventory(old.checked(case["parent"], case["parent_sha"]))
        ref = {n: old.panel.xyz(parent[*site, n]) for n in (*ANCHORS, *old.light.NAMES)}
        fixed = old.panel.inventory(data)
        frame = {n: old.panel.xyz(fixed[*site, n]) for n in ANCHORS}
        if any(frame[n] != ref[n] for n in frame):
            raise ValueError("anchor drift")
        for arm in ARMS:
            group = [r for r in attempts if r["source_sha"] == d and r["arm"] == arm]
            valid = []
            for r in group:
                if r["issues"]:
                    continue
                f = grid[int(r["index"])]["fit"]
                if f["output_sha"] != r["staged_sha"] or f["issues"]:
                    raise ValueError("stage mismatch")
                exact, sym = distances(f["candidate"], ref)
                chi = metrics(old.seed.angles(frame | f["candidate"]), old.seed.angles(ref))
                valid.append(dict(**r, exact=exact, sym=sym, **chi))
            winners = [r for r in valid if r["winner"] == "1"]
            if len(winners) != int(bool(valid)):
                raise ValueError("winner count")
            w = winners[0] if winners else {}
            item = evidence.get((d, w.get("index"), w.get("staged_sha")))
            results.append(
                dict(
                    source_sha=d,
                    case=case["label"],
                    arm=arm,
                    passed=len(valid),
                    triples=len({r["triplet"] for r in group}),
                    passing_triples=len({r["triplet"] for r in valid}),
                    available=int(any(r["sym"] <= 1 for r in valid)),
                    exact_available=int(any(r["exact"] <= 1 for r in valid)),
                    **{
                        f"through{i}": max((r[f"through{i}"] for r in valid), default=0)
                        for i in range(1, 5)
                    },
                    index=w.get("index", ""),
                    staged_sha=w.get("staged_sha", ""),
                    sym=w.get("sym", ""),
                    exact=w.get("exact", ""),
                    broad=int(broad(item)) if item else "",
                    quality=int(quality(item)) if item else "",
                    full=int(hit(item)) if item else "",
                )
            )
    archive.write(root / "results.csv", results)


if __name__ == "__main__":
    root = Path(sys.argv[2])
    mode = sys.argv[1]
    if mode == "freeze":
        freeze(root)
    else:
        more = ("attempts.csv",) if mode == "report" else ()
        if seal(root, *more) != sys.argv[3] or json.loads((root / "plan.json").read_bytes())[
            "script"
        ] != sha(Path(__file__).read_bytes()):
            raise ValueError("seal")
        {"live": live, "report": report}[mode](root)
