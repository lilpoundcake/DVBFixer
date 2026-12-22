"""Freeze independent ARG searches on the historical 18 + 10 masks."""

import json
import sys
from pathlib import Path

from scripts import light_arg_seed as seed
from scripts.light_arg_seed import joint, light, panel
from scripts.trial_transfer import write

PANELS = {"development": 18, "transfer": 10}


def masks():
    seen = set()
    for name, count in PANELS.items():
        archive = Path("tmp") / panel.ARCHIVES[name]
        frozen = json.loads((archive / "freeze.json").read_bytes())
        cases = {
            d: item["case"]
            for d, item in json.loads(panel.checked(archive / "grid.json", frozen["grid.json"])).items()
        }
        if len(cases) != count or seen.intersection(cases):
            raise ValueError(f"unexpected mask coverage: {name}")
        seen.update(cases)
        for d, case in cases.items():
            (target,) = case["targets"]
            if (
                case["source_sha"] != d
                or target["res"] != "ARG"
                or sorted(target["names"]) != light.NAMES
            ):
                raise ValueError(f"invalid mask: {d}")
            yield name, case, panel.checked(case["input"], d), tuple(target["site"])


def freeze(root):
    root.mkdir()
    files = [__file__, seed.__file__, light.__file__, panel.__file__, joint.__file__]
    hashes = {str(p): panel.sha(p.read_bytes()) for p in map(Path, files)}
    rule = seed.RULE.replace("Six reused", "18 development and 10 transfer")
    joint.save(root / "rule.json", dict(rule=rule, hashes=hashes, panel=str(root / "cache")))
    logs, grid, picks = [], {}, []
    for name, case, source, site in masks():
        d = case["source_sha"]
        attempts, best, output = seed.search(source, site, root / d)
        i = best["index"] if best else ""
        if output:
            (root / d / "winner.pdb").write_bytes(output)
        row = dict(case=case["label"], source_sha=d, index=i, refusal="" if best else "all refused")
        log = dict(row, panel=name, attempts=attempts)
        joint.save(root / d / "attempts.json", log)
        logs.append(log)
        picks.append(row)
        grid[d] = dict(
            case=case,
            poses={i: best["candidate"]} if best else {},
            first=int(i) if i else None,
            spread=[],
        )
    joint.save(root / "trace.json", logs)
    joint.save(root / "grid.json", grid)
    write(root / "picks.csv", picks)
    joint.save(
        root / "freeze.json",
        {
            n: panel.sha((root / n).read_bytes())
            for n in ("rule.json", "grid.json", "trace.json", "picks.csv")
        },
    )


if __name__ == "__main__":
    mode, folder = sys.argv[1:]
    {"freeze": freeze, "replay": panel.replay}[mode](Path(folder))
