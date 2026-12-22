"""Report descriptive ARG results without conditioning publication on accuracy."""

import statistics
import sys
from pathlib import Path

from scripts.trial_summary import read


def metrics(rows):
    results = {}
    for r in rows:
        arm = results.setdefault(r["method"], {})
        if r["source_sha"] in arm:
            raise ValueError("duplicate choice")
        arm[r["source_sha"]] = r
    if not results:
        raise ValueError("empty panel")
    expected = next(iter(results.values())).keys()
    if any(group.keys() != expected for group in results.values()):
        raise ValueError("incomplete method")
    for name, group in results.items():
        published = [r for r in group.values() if r.get("pdb_sha")]
        scores = [float(r["sym_rmsd"]) for r in published]
        stats = dict(
            planned=len(group),
            published=len(scores),
            median=statistics.median(scores) if scores else None,
            hits=sum(s <= 1 for s in scores),
        )
        for prefix, failure, site, local in (
            ("initial", "failed", "before_site", "wide"),
            ("analytic", "after_failed", "after_site", "after_wide"),
        ):
            passed = [r for r in published if not r[failure]]
            valid = [r for r in passed if r[site] == "1" and r[local] == "0"]
            stats[prefix] = dict(
                broad=len(passed),
                clean=len(valid),
                pairs=sum(int(r[local]) for r in published),
                hits=[r["case"] for r in valid if float(r["sym_rmsd"]) <= 1],
            )
        for other in ("legacy", "shared-heavy", "planar"):
            if other == name or other not in results:
                continue
            diffs = []
            for key, r in group.items():
                b = results[other][key]
                if r.get("pdb_sha") and b.get("pdb_sha") and not r["failed"] and not b["failed"]:
                    diffs.append(float(r["sym_rmsd"]) - float(b["sym_rmsd"]))
            stats[other] = (
                len(diffs),
                sum(d < 0 for d in diffs),
                sum(d > 0 for d in diffs),
                statistics.mean(diffs) if diffs else None,
            )
        yield name, stats


if __name__ == "__main__":
    for method, summary in metrics(read(Path(sys.argv[1]))):
        print(method, summary)
