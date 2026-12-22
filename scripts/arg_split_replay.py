"""Exploratory one extra proximal fit from the original winning grid start."""

import json
import sys
from pathlib import Path

from scripts import arg_split_fit as fit
from scripts import arg_split_readback as audit
from scripts.arg_loss import load
from scripts.arg_medoid import sha, write
from scripts.ccd_fast import _bind
from scripts.shortlist_trial import old

PIN = "e039d38d27c4682fabcb772818905a6febd86de892bc9d105c9738270818ac0e"
RULE = """Post hoc after seeing split heavy results. Fix the original ten-start
winner, repeat one fit from its original staged coordinates with softened
chi1-2, no reranking. Demand same start and exact archived proximal fit.
On failed extra fit retain admitted original and record rejection. Seal
before downstream; prepare only missing stage hashes. One additional
optimization, not a ten-attempt arm. No claim of prospective validation."""


def extra(data, site, index):
    fast = fit.build(fit.ARMS["proximal"]).__globals__["fast"]

    def one(grid):
        [selected] = [r for r in grid if str(r[1]) == index]
        return [selected]

    search = _bind(fast.search, _grid=_bind(fast._grid, sorted=one))
    [attempt], _, _ = search(data, site)
    return attempt


def decide(base, proposal, attempt):
    if any(base[k] != proposal[k] for k in ("source_sha", "index", "start_sha", "position")):
        raise ValueError("unmatched start")
    if (attempt["start_sha"], attempt["output_sha"], ";".join(attempt["issues"])) != (
        proposal["start_sha"],
        proposal["staged_sha"],
        proposal["issues"],
    ):
        raise ValueError("replay drift")
    return base if proposal["issues"] else proposal


def freeze(root):
    root.mkdir()
    (root / "plan.json").write_text(
        json.dumps(dict(rule=RULE, script=sha(Path(__file__).read_bytes()), table=PIN), indent=2)
    )
    table = audit.DOC / "arg-split-fit-choices-2026-12-22.csv"
    old.checked(table, PIN)
    rows = load("arg-split-fit-choices")
    base = {r["source_sha"]: r for r in audit.select(rows, "control")}
    proposals = {(r["source_sha"], r["index"]): r for r in rows if r["arm"] == "proximal"}
    choices = []
    for case, data, site in old.masks():
        d = case["source_sha"]
        b = base.pop(d)
        p = proposals[d, b["index"]]
        a = extra(data, site, b["index"])
        winner = decide(b, p, a)
        choices.append(
            dict(
                source_sha=d,
                index=b["index"],
                start_sha=b["start_sha"],
                extra_sha=p["staged_sha"],
                rejected=p["issues"],
                staged_sha=winner["staged_sha"],
            )
        )
    if base or len(choices) != 34:
        raise ValueError("incomplete")
    write(root / "choices.csv", choices)
    print(fit.archive.seal(root))


def prepare(root, pin):
    if fit.archive.seal(root) != pin:
        raise ValueError("seal")
    known = {
        audit.key(r)
        for r in fit.archive.read("shortlist-all") + audit.read("soft-readback", audit.SOFT)
    }
    rows = load("arg-split-fit-choices")
    for arm in ("proximal", "distal"):
        known.update(map(audit.key, audit.select(rows, arm)))
    poses = {audit.key(r): r for r in rows if not r["issues"]}
    tasks = [
        poses[audit.key(r)]
        for r in audit.audit.read(root / "choices.csv")
        if audit.key(r) not in known
    ]
    cases = {case["source_sha"]: case for case, _, _ in old.masks()}
    if tasks:
        write(root / "readbacks.csv", list(audit.prepare(root / "extra", tasks, cases)))
    print(len(tasks))


if __name__ == "__main__":
    root = Path(sys.argv[1])
    if len(sys.argv) == 2:
        freeze(root)
    else:
        prepare(root, sys.argv[2])
