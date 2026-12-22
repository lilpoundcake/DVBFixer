"""Historical ARG replay: lists, decide <lists SHA>, report <decisions SHA>."""

import csv
import hashlib
import json
import math
import sys
from itertools import product
from pathlib import Path
from statistics import median

from scripts.arg_loss import PANELS, findings, unique

OUT = Path("tmp/arg-branch-01")
RANK = Path("tmp/ccd-rank-01")
FIT = Path("tmp/ccd-availability-01")
PROTOCOL = "76213834736bc42eaaeab953dd23e4869fa1abf6c917fb0dfb438efa64d20886"
TRACE = "c7dadbcf0146145d4e2e08d14a1a01cfd08a73949a5651e7d22981f596d00d9d"
GRID = "4dd5e861b950baf782be31ec876515c38afb02846f9a012dfcda15730744f988"
POSES = "d7843fa06b1b25d4a089fe9912c44f591265b83aefeb1a23c6779711fc85b4fd"
PINS = {
    "arg-budget-attempts": "6f7e1702bd2135ccf92c01bf98dbfdafe12355846eb1fab5aeb23b03fe24cb1f",
    "arg-budget-choices": "1cdd6429df9765a835d16c7a1ee9a43495d85c75f4babb9821aec072ab02b67a",
    "arg-budget-results": "ead1135528ffdd55b1652cdef54c9541d53ab86c0d27b1faabb854a57d2ed810",
    "shortlist-all": "2a1bdb5dbeaeb6adc0bff15b949dde4b62b183ad03ac4747a7201bbb11765eb3",
}
ARMS = {"control": None, "chi3": 2, "chi4": 3}
CHI = list(product((-60, 60, 180), repeat=4))


def sha(data):
    return hashlib.sha256(data).hexdigest()


def checked(path, pin):
    data = path.read_bytes()
    if sha(data) != pin:
        raise ValueError(f"SHA mismatch: {path.name}")
    return data


def read(data):
    return list(csv.DictReader(data.decode().splitlines()))


def doc(name):
    return read(checked(Path(f"docs/research/{name}-2026-12-22.csv"), PINS[name]))


def write(name, rows):
    with (OUT / name).open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def seal(name, files):
    paths = [Path(__file__), Path("scripts/arg_loss.py"), *(OUT / f for f in files)]
    write(name, [dict(name=p.name, sha=sha(p.read_bytes())) for p in paths])
    print(sha((OUT / name).read_bytes()))


def verify(name, pin):
    for r in read(checked(OUT / name, pin)):
        base = Path("scripts") if r["name"].endswith(".py") else OUT
        checked(base / r["name"], r["sha"])


def plan(order, axis):
    if len(order) < 15 or len(set(order)) != len(order):
        raise ValueError("clear coverage")
    chosen = dict.fromkeys(order[:5], "")
    if axis is not None:
        for i in order[:5]:
            for j in order[5:]:
                if j in chosen or CHI[i][:axis] != CHI[j][:axis]:
                    continue
                if CHI[i][axis] != CHI[j][axis]:
                    chosen[j] = str(i)
                    break
    for j in order[5:]:
        if len(chosen) == 10:
            break
        chosen.setdefault(j, "")
    return chosen


def lists():
    checked(OUT / "protocol.csv", PROTOCOL)
    pins = json.loads(checked(RANK / "freeze.json", TRACE))
    trace = json.loads(checked(RANK / "trace.json", pins["trace.json"]))
    if len(trace) != 34:
        raise ValueError("mask count")
    starts, clear = [], []
    for d, group in trace.items():
        rows = group["rows"]
        if [(r["index"], tuple(r["chi"])) for r in rows] != [
            (str(i), chi) for i, chi in enumerate(CHI)
        ]:
            raise ValueError("grid drift")
        ordered = sorted(rows, key=lambda r: (r["initial"], int(r["index"])))
        order = [int(r["index"]) for r in ordered if r["clear"]]
        for k, i in enumerate(order, 1):
            clear.append(dict(source_sha=d, position=k, index=i, initial=rows[i]["initial"]))
        for arm, axis in ARMS.items():
            for slot, (i, anchor) in enumerate(plan(order, axis).items(), 1):
                starts.append(
                    dict(
                        source_sha=d,
                        arm=arm,
                        slot=slot,
                        index=i,
                        position=order.index(i) + 1,
                        anchor=anchor,
                    )
                )
    write("clear.csv", clear)
    write("lists.csv", starts)
    seal("search.csv", ["protocol.csv", "clear.csv", "lists.csv"])


def key(r):
    return r["source_sha"], r["index"]


def control(name):
    return unique((r for r in doc(name) if r["budget"] == "10"), lambda r: r["source_sha"])


def choose(pool):
    valid = [r for r in pool if not r["issues"]]
    return len(valid), max(valid, key=lambda r: float(r["score"]))


def decide(pin):
    verify("search.csv", pin)
    files = json.loads(checked(FIT / "freeze.json", GRID))["files"]
    attempts = unique(doc("arg-budget-attempts"), key)
    labels = {}
    grid = {}
    for r in read((OUT / "clear.csv").read_bytes()):
        d, i = key(r)
        a = attempts[d, i]
        if d not in labels:
            grid = json.loads(checked(FIT / f"{d}.json", files.pop(d)))
            labels[d] = a["case"]
        f = grid[int(i)]["fit"]
        if (
            a["case"] != labels[d]
            or a["position"] != r["position"]
            or f["index"] != i
            or f["initial_overlap"] != float(r["initial"])
            or f["output_sha"] != a["staged_sha"]
            or ";".join(f["issues"]) != a["issues"]
            or bool(a["issues"]) == bool(a["score"])
            or (a["score"] and not math.isfinite(float(a["score"])))
        ):
            raise ValueError("attempt drift")
    if (
        files
        or len(set(labels.values())) != 34
        or len(attempts) != len(read((OUT / "clear.csv").read_bytes()))
    ):
        raise ValueError("attempt coverage")
    refs = control("arg-budget-choices")
    starts = [attempts[key(r)] | r for r in read((OUT / "lists.csv").read_bytes())]
    choices = []
    for d, label in labels.items():
        for arm in ARMS:
            pool = [r for r in starts if r["source_sha"] == d and r["arm"] == arm]
            count, best = choose(pool)
            c = dict(
                source_sha=d,
                case=label,
                arm=arm,
                starts=str(len(pool)),
                valid=str(count),
                index=best["index"],
                staged_sha=best["staged_sha"],
            )
            if arm == "control":
                ref = refs.pop(d)
                if any(c[k] != v for k, v in ref.items() if k != "budget"):
                    raise ValueError("control drift")
            choices.append(c)
    if refs:
        raise ValueError("extra controls")
    write("starts.csv", starts)
    write("choices.csv", choices)
    seal(
        "decisions.csv",
        ["search.csv", "protocol.csv", "clear.csv", "lists.csv", "starts.csv", "choices.csv"],
    )


def full(sym, record):
    if sym > 1:
        return 0
    return "" if record is None else int(not findings(record))


def attainable(values):
    return 1 if 1 in values else ("" if "" in values else 0)


def summarize(results):
    base = {r["case"]: r for r in results if r["arm"] == "control"}
    for panel, n in {"all": 34, **PANELS}.items():
        for arm in ARMS:
            group = [r for r in results if r["arm"] == arm and panel in ("all", r["panel"])]
            if len(group) != n:
                raise ValueError("panel coverage")
            for metric in ("sym", "exact", "full"):
                row = dict(
                    panel=panel,
                    arm=arm,
                    metric=metric,
                    masks=n,
                    changed=sum(r["index"] != base[r["case"]]["index"] for r in group),
                    median=median(float(r[metric]) for r in group) if metric != "full" else "",
                )
                for field in ("starts", "valid", "archived", "winner_archived"):
                    row[field] = sum(int(r[field]) for r in group)
                for endpoint in ("available", "hit"):
                    k = metric + "_" + endpoint
                    pairs = [(r["case"][5:9], r[k], base[r["case"]][k]) for r in group]
                    row[endpoint] = sum(a == 1 for _, a, b in pairs)
                    row[endpoint + "_unknown"] = sum(a == "" for _, a, b in pairs)
                    for label, change in (("gain", (1, 0)), ("loss", (0, 1))):
                        row[endpoint + "_" + label] = ";".join(
                            c for c, a, b in pairs if (a, b) == change
                        )
                yield row


def report(pin):
    verify("decisions.csv", pin)
    starts = read((OUT / "starts.csv").read_bytes())
    refs = control("arg-budget-results")
    poses = unique(read(checked(FIT / "poses.csv", POSES)), lambda r: (r["case"], r["index"]))
    archive = unique(doc("shortlist-all"), key)
    attempts = unique(doc("arg-budget-attempts"), key)
    if (
        len(poses) != 34 * 81
        or len(archive) != 366
        or set(archive)
        != {k for k, a in attempts.items() if not a["issues"] and int(a["position"]) <= 15}
    ):
        raise ValueError("archive coverage")
    panels = {}
    for k, item in archive.items():
        a = attempts[k]
        p = poses[a["case"], a["index"]]
        if (
            item["staged_sha"] != a["staged_sha"]
            or item["case"] != a["case"]
            or item["method"] != "position" + a["position"]
            or item["panel"] != panels.setdefault(k[0], item["panel"])
            or not abs(float(item["sym_rmsd"]) - float(p["fit"])) < 1e-6
            or not abs(float(item["exact_rmsd"]) - float(p["fit_exact"])) < 1e-6
        ):
            raise ValueError("archive identity")
    results = []
    for c in read((OUT / "choices.csv").read_bytes()):
        d = c["source_sha"]
        pool = []
        for a in starts:
            if a["source_sha"] != d or a["arm"] != c["arm"]:
                continue
            p = poses[a["case"], a["index"]]
            if (
                p["fit_fail"] != a["issues"]
                or not 0 <= float(p["fit"]) <= float(p["fit_exact"]) < math.inf
            ):
                raise ValueError("pose drift")
            if not a["issues"]:
                pool.append(
                    dict(
                        a,
                        sym=p["fit"],
                        exact=p["fit_exact"],
                        archived=int(key(a) in archive),
                        full=full(float(p["fit"]), archive.get(key(a))),
                    )
                )
        (winner,) = [a for a in pool if key(a) == key(c) and a["staged_sha"] == c["staged_sha"]]
        r = dict(
            c,
            panel=panels[d],
            archived=sum(a["archived"] for a in pool),
            winner_archived=winner["archived"],
            full_hit=winner["full"],
            full_available=attainable([a["full"] for a in pool]),
        )
        for m in ("sym", "exact"):
            r[m] = winner[m]
            r[m + "_hit"] = int(float(winner[m]) <= 1)
            r[m + "_available"] = int(any(float(a[m]) <= 1 for a in pool))
        if c["arm"] == "control":
            ref = refs.pop(d)
            if any(str(r[k]) != v for k, v in ref.items() if k != "budget"):
                raise ValueError("control outcomes")
        results.append(r)
    summary = list(summarize(results))
    if refs or sum(r["full_hit"] for r in results if r["arm"] == "control") != 12:
        raise ValueError("control coverage")
    write("results.csv", results)
    write("summary.csv", summary)
    seal("freeze.csv", ["decisions.csv", "results.csv", "summary.csv"])


if __name__ == "__main__":
    {"lists": lists, "decide": decide, "report": report}[sys.argv[1]](*sys.argv[2:])
