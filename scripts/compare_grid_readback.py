"""Pair frozen grid readback with both prepare controls without dropping refusals."""

import argparse
import csv
import json
from pathlib import Path

from scripts.summarize_long_pairs import ARMS, paired, summarize


def compare(originals, choices):
    baseline = list(paired(originals))
    if not baseline:
        raise ValueError("empty controls")
    methods = {}
    for row in choices:
        lookup = methods.setdefault(row["method"], {})
        if row["source_sha"] in lookup:
            raise ValueError("repeated selection for same mask")
        lookup[row["source_sha"]] = row
    for method, lookup in methods.items():
        if set(lookup) != {a["source_sha"] for a, _ in baseline}:
            raise ValueError(f"{method}: changed mask set")
        for i, control in enumerate(ARMS):
            pairs = []
            for pair in baseline:
                ref = pair[i]
                chosen = lookup[ref["source_sha"]]
                if chosen["case"] != ref["case"]:
                    raise ValueError("case mismatch")
                if chosen["published"] == "True" and any(
                    chosen[k] != ref[k] for k in ("parent_sha", "mask", "residues", "target_ids")
                ):
                    raise ValueError("different parent or target")
                pairs.append((chosen, ref))
            summary = summarize(pairs)
            summary["selection"] = summary.pop("shared-heavy")
            summary["control"] = summary.pop("legacy")
            for key in ("both_intact", "both_passed"):
                stats = summary[key]
                stats["selection_closer"] = stats.pop("shared_closer")
            yield dict(method=method, against=control, **summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("controls", type=Path)
    parser.add_argument("choices", type=Path)
    parser.add_argument("--by-parent", action="store_true")
    args = parser.parse_args()
    with args.controls.open() as a, args.choices.open() as b:
        controls, choices = list(csv.DictReader(a)), list(csv.DictReader(b))
    reports = list(compare(controls, choices))
    if args.by_parent:
        for parent in sorted({r["parent_sha"] for r in controls if r["arm"] in ARMS}):
            subset = [r for r in controls if r["parent_sha"] == parent]
            hashes = {r["source_sha"] for r in subset}
            selections = [r for r in choices if r["source_sha"] in hashes]
            reports.extend(dict(parent_sha=parent, **item) for item in compare(subset, selections))
    print(json.dumps(reports, indent=2))
