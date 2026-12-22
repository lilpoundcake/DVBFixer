"""Post hoc upper bound for changing just the incremental crystal bonus."""

import csv
import json
import sys
from fractions import Fraction as F
from pathlib import Path

from scripts import arg_envelope as env
from scripts import arg_medoid as archive
from scripts.arg_dominance import IMAGE, load
from scripts.ccd_pairs import FLAGGED, RELATED, broad, hit, quality

RULE = """Historical 263 passing fits. Exact decimal control + 2*x*(after-before),
x>=0, original order ties. Distinct slopes differ by at least 2, so all
crossings lie below 1 + range of controls. Freeze partitions before joining.
Post hoc diagnostic; report full changes vs x=0, omit related, quality,
broad and 1A19 regression. No tuning or new H."""


def partition():
    rows = load("image-contacts", IMAGE)
    values = [F(r["control"]) for r in rows]
    bound = 1 + max(values) - min(values)
    groups = {}
    for r in rows:
        groups.setdefault(r["source_sha"], []).append(r)
    if len(groups) != 34 or len(rows) != 263:
        raise ValueError("coverage")
    for group in groups.values():
        group.sort(key=lambda r: int(r["position"]))
        lines = [(2 * bound * (int(r["after"]) - int(r["before"])), F(r["control"])) for r in group]
        for i, r in enumerate(group):
            s = env.span(lines, i)
            if lines[i][0] < 0 or any(
                env.contains(s, x) != bool(int(r[k]))
                for x, k in [(0, "pick_control"), (1 / bound, "pick_augmented")]
            ):
                raise ValueError("control drift")
            if s:
                lo, hi, l, h = s
                yield dict(
                    source_sha=r["source_sha"],
                    index=r["index"],
                    staged_sha=r["staged_sha"],
                    lo=lo * bound,
                    hi=hi * bound if hi < 1 else "inf",
                    left=l,
                    right=h if hi < 1 else 0,
                )


def report(rows):
    refs = {r["staged_sha"]: r for r in archive.read("shortlist-all")}
    events = {F(0), F(1)}
    choices = []
    for r in rows:
        item = refs.pop(r["staged_sha"])
        if any(item[k] != r[k] for k in ("source_sha", "index")):
            raise ValueError("identity")
        lo = F(r["lo"])
        hi = F(r["hi"]) if r["hi"] != "inf" else float("inf")
        events.add(lo)
        if hi != float("inf"):
            events.add(hi)
        choices.append((item, (lo, hi, int(r["left"]), int(r["right"]))))

    def pick(x):
        selected = [r for r, s in choices if env.contains(s, x)]
        if len(selected) != 34 or len({r["source_sha"] for r in selected}) != 34:
            raise ValueError("partition")
        return {r["case"][5:9]: r for r in selected}

    base = pick(0)
    cuts = sorted(events)
    for lo, hi in zip(cuts, [*cuts[1:], None], strict=True):
        for point, x in [(1, lo), (0, (lo + hi) / 2 if hi else lo + 1)]:
            selected = pick(x)
            yield dict(
                start=float(lo),
                end=float(lo) if point else float(hi) if hi else "inf",
                point=point,
                changed=sum(r["index"] != base[k]["index"] for k, r in selected.items()),
                broad=sum(map(broad, selected.values())),
                quality=sum(map(quality, selected.values())),
                full=sum(map(hit, selected.values())),
                omit=sum(hit(r) for k, r in selected.items() if k not in FLAGGED | RELATED),
                gains=";".join(k for k, r in selected.items() if hit(r) and not hit(base[k])),
                losses=";".join(k for k, r in selected.items() if hit(base[k]) and not hit(r)),
                **{k: selected[k]["sym_rmsd"] for k in ("1A19", "1GVP", "1IHB", "1A32")},
            )


if __name__ == "__main__":
    root = Path(sys.argv[1])
    plan = dict(
        rule=RULE,
        source=IMAGE,
        archive=archive.PINS["shortlist-all"],
        scripts={
            p.name: archive.sha(p.read_bytes())
            for p in (Path(__file__), Path(env.__file__), Path("scripts/arg_dominance.py"))
        },
    )
    if len(sys.argv) == 2:
        root.mkdir()
        (root / "plan.json").write_text(json.dumps(plan, indent=2))
        archive.write(root / "choices.csv", list(partition()))
        print(archive.seal(root))
    else:
        if (
            archive.seal(root) != sys.argv[2]
            or json.loads((root / "plan.json").read_bytes()) != plan
        ):
            raise ValueError("seal")
        with (root / "choices.csv").open() as stream:
            archive.write(root / "results.csv", list(report(csv.DictReader(stream))))
