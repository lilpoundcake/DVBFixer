"""Read downstream evidence only after the ten-start medoids are frozen."""

import csv
import json
import sys
from pathlib import Path
from statistics import median

from scripts import arg_medoid as trial
from scripts.ccd_pairs import FLAGGED, RELATED, broad, hit, quality


def evaluate(rows):
    evidence = {
        (r["source_sha"], r["index"], r["staged_sha"]): r for r in trial.read("shortlist-all")
    }
    if len(evidence) != 366 or len(rows) != 263:
        raise ValueError("coverage")
    groups = {}
    for r in rows:
        item = evidence.pop((r["source_sha"], r["index"], r["staged_sha"]))
        group = groups.setdefault(r["source_sha"], [])
        if int(r["rank"]) != len(group) + 1:
            raise ValueError("rank")
        group.append((r, item))
    if len(groups) != 34:
        raise ValueError("mask count")
    for d, group in groups.items():
        for k in (1, 3, 5):
            pool = group[:k]
            i = 0
            if k > 1:
                i = min(range(len(pool)), key=lambda j: float(pool[j][0][f"cost{k}"]))
                if [j for j, (r, _) in enumerate(group) if r[f"pick{k}"] == "1"] != [i]:
                    raise ValueError("selection drift")
            r, item = pool[i]
            yield dict(
                source_sha=d,
                case=item["case"],
                panel=item["panel"],
                k=k,
                size=len(pool),
                rank=i + 1,
                index=r["index"],
                staged_sha=r["staged_sha"],
                broad=int(broad(item)),
                quality=int(quality(item)),
                full=int(hit(item)),
                exact=item["exact_rmsd"],
                sym=item["sym_rmsd"],
                available=sum(hit(x) for _, x in pool),
            )


def summarize(results):
    base = {r["source_sha"]: r for r in results if r["k"] == 1}
    for panel, n in (("all", 34), ("development", 18), ("transfer", 10), ("six", 6), ("omit", 25)):
        for k in (1, 3, 5):
            rows = [
                r
                for r in results
                if r["k"] == k
                and (
                    panel in ("all", r["panel"])
                    or (panel == "omit" and r["case"][5:9] not in FLAGGED | RELATED)
                )
            ]
            if len(rows) != n:
                raise ValueError("panel")
            pairs = [(r, base[r["source_sha"]]) for r in rows]
            common = [(r, b) for r, b in pairs if r["broad"] and b["broad"]]
            yield dict(
                panel=panel,
                k=k,
                n=n,
                changed=sum(r["index"] != b["index"] for r, b in pairs),
                broad=sum(r["broad"] for r in rows),
                quality=sum(r["quality"] for r in rows),
                full=sum(r["full"] for r in rows),
                attainable=sum(r["available"] > 0 for r in rows),
                uniform=sum(r["available"] / r["size"] for r in rows),
                gained=";".join(r["case"][5:9] for r, b in pairs if r["full"] > b["full"]),
                lost=";".join(r["case"][5:9] for r, b in pairs if r["full"] < b["full"]),
                common=len(common),
                sym=median(float(r["sym"]) for r, _ in common),
                control=median(float(b["sym"]) for _, b in common),
                exact=median(float(r["exact"]) for r, _ in common),
            )


def run(root, pin):
    plan = json.loads((root / "plan.json").read_bytes())
    if trial.seal(root) != pin or trial.sha(Path(trial.__file__).read_bytes()) != plan["code"]:
        raise ValueError("unsealed")
    with (root / "choices.csv").open() as stream:
        results = list(evaluate(list(csv.DictReader(stream))))
    summary = list(summarize(results))
    trial.write(root / "results.csv", results)
    trial.write(root / "summary.csv", summary)


if __name__ == "__main__":
    run(Path(sys.argv[1]), sys.argv[2])
