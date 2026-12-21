"""Reference-free selection among saved crystal, support and shared prepare pairs."""

import csv
import json
import sys
from pathlib import Path

from scripts.probe_h_ranked_rotamers import baseline_readback
from scripts.probe_matched_coverage import evaluate
from scripts.probe_public_branch_panel import sha
from scripts.readback_matched_coverage import readback


def main(panel, grid, out):
    out.mkdir()
    choices = {(r["case"], r["method"]): r for r in json.loads((grid / "blind.json").read_bytes())}
    cases = json.loads((panel / "plan.json").read_bytes())
    decisions = []
    for c in cases:
        label = c["label"]
        source = Path(c["input"]).read_bytes()
        if sha(source) != c["source_sha"]:
            raise ValueError("mask changed")
        attempts = {}
        for method in ("crystal", "support", "shared"):
            root = panel / label
            if method != "shared":
                row = choices[label, method]
                if row["source_sha"] != c["source_sha"]:
                    raise ValueError("grid mask mismatch")
                if row["index"] is None:
                    continue
                root = grid / label / str(row["index"])
            path = root / "shared-heavy/prepared.pdb"
            if not path.exists():
                attempts[method] = ["unpublished"]
                continue
            checks = baseline_readback(path, source, c["targets"][0])
            attempts[method] = [k for k, ok in checks.items() if not ok]
            if all(checks.values()):
                decisions.append(
                    dict(
                        case=label,
                        selected=method,
                        attempts=attempts,
                        pdb=str(path),
                        pdb_sha=sha(path.read_bytes()),
                        dat_sha=sha(path.with_suffix(".dat").read_bytes()),
                    )
                )
                break
        else:
            decisions.append(dict(case=label, selected="none", attempts=attempts))
    (out / "blind.json").write_text(json.dumps(decisions, indent=2))
    rows = []
    for c, decision in zip(cases, decisions, strict=True):
        row = dict(
            case=c["label"],
            source_sha=c["source_sha"],
            method="guarded",
            selected=decision["selected"],
            published="False",
        )
        if decision["selected"] != "none":
            path = Path(decision["pdb"])
            if (
                sha(path.read_bytes()) != decision["pdb_sha"]
                or sha(path.with_suffix(".dat").read_bytes()) != decision["dat_sha"]
            ):
                raise ValueError("selected output changed")
            directory = out / c["label"]
            directory.mkdir()
            (directory / "input.pdb").write_bytes(Path(c["input"]).read_bytes())
            (directory / "shared-heavy").symlink_to(path.parent, target_is_directory=True)
            case = dict(c, input=str(directory / "input.pdb"))
            row.update({k: str(v) for k, v in evaluate(case, "shared-heavy").items()})
            readback(case, row)
            row.update(pdb_sha=decision["pdb_sha"], dat_sha=decision["dat_sha"])
        rows.append(row)
    with (out / "verified.csv").open("x") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=dict.fromkeys(k for r in rows for k in r), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main(*(Path(p).resolve() for p in sys.argv[1:]))
