"""Descriptive paired readback for long after-CB masks; no independence assumption."""

import csv
import json
import math
import sys
from pathlib import Path
from statistics import median

ARMS = ("shared-heavy", "legacy")


def paired(rows):
    groups = {}
    for row in rows:
        arm = row["arm"]
        if arm not in ARMS:
            continue
        if row["section"] != "long" or row["depth"] != "after-CB":
            raise ValueError("unexpected mask class")
        group = groups.setdefault(row["source_sha"], {})
        if arm in group:
            raise ValueError("duplicate masked input")
        group[arm] = row
    for digest, group in groups.items():
        if not digest or group.keys() != set(ARMS):
            raise ValueError("missing paired input")
        left, right = (group[k] for k in ARMS)
        for field in ("case", "parent_sha", "mask", "residues", "target_ids"):
            if not left[field] or left[field] != right[field]:
                raise ValueError(f"mismatched {field}")
        yield left, right


def intact(row):
    return (
        row["published"] == "True"
        and int(row["shared"]) > 0
        and row["global_D"] == "0"
        and all(
            row[k] == "True"
            for k in (
                "restored",
                "targets_owned",
                "dat_exact",
                "fixed_all",
                "exact_heavy",
                "target_heavy_edges",
                "target_stereo",
            )
        )
    )


def passed(row):
    return intact(row) and row["pass"] == "True"


def error(row):
    value = float(row["sym_rmsd"])
    if not math.isfinite(value) or value < 0:
        raise ValueError("invalid RMSD")
    return value


def summarize(pairs):
    result = dict(masks=len(pairs), parents=len({a["parent_sha"] for a, _ in pairs}))
    for i, arm in enumerate(ARMS):
        rows = [p[i] for p in pairs]
        result[arm] = dict(
            published=sum(r["published"] == "True" for r in rows),
            intact=sum(map(intact, rows)),
            passed=sum(map(passed, rows)),
            passed_within_one=sum(passed(r) and error(r) <= 1 for r in rows),
        )
    for key, check in (("both_intact", intact), ("both_passed", passed)):
        matched = [(error(a), error(b)) for a, b in pairs if check(a) and check(b)]
        result[key] = dict(
            n=len(matched),
            shared_closer=sum(a < b for a, b in matched),
            tied=sum(a == b for a, b in matched),
            medians=[median(col) for col in zip(*matched)],
            median_delta=median(a - b for a, b in matched) if matched else None,
            over_two=[sum(v > 2 for v in col) for col in zip(*matched)],
        )
    result["lost_pass"] = [a["case"] for a, b in pairs if passed(b) and not passed(a)]
    result["gained_pass"] = [a["case"] for a, b in pairs if passed(a) and not passed(b)]
    return result


if __name__ == "__main__":
    with Path(sys.argv[1]).open() as stream:
        data = list(paired(csv.DictReader(stream)))
    if not data:
        raise ValueError("empty panel")
    print(json.dumps(summarize(data), indent=2))
