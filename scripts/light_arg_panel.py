"""Freeze local choices on the archived 18/10/6, then run full readback separately."""

import json
import math
import sys
from pathlib import Path

from dvbfixer.ffutils.dat import DatRecord
from scripts import joint_arg_fit as joint
from scripts import light_arg as light
from scripts.dec22_refine import PROBE, audit, image_gap, inventory, offset, sha, verify_stage, xyz
from scripts.joint_arg_relax import PANELS, admitted
from scripts.joint_arg_report import verify_pick
from scripts.trial_arg_combined import checked
from scripts.trial_summary import read
from scripts.trial_transfer import validate_frame, write

ARCHIVES = {
    "development": "joint-fit-dev-01",
    "transfer": "joint-fit-transfer-01",
    "six": "joint-arg-fit-01",
}
RULE = """One local solve for each of the five frozen corrected radial starts per mask.
Same joint overlap excess penalty and angular penalties. Four chi +/-25 degrees;
CH2 rigid rotations about the incoming bond +/-3 degrees; in-plane N-H rotations
+/-6 degrees. Only supplied atoms and the eleven analytical side H. Allow short
N/O and donor H/O distances for standard backbone O and water O only. No charges.
Keep joint rounded nonworsening, convergence, H-shift, CD plane, independent heavy
and self-inclusive image checks. Max radial - 4*after, ties first. No fallback.
Primary: optimized H quality and <=1 A symmetric RMSD against radial_five analytical.
Also compare archived joint, prepared and analytical H, exact RMSD and all losses.
All masks retrospective; inherited starts and search excluded from local timings."""


def sources(panel):
    root = Path("tmp") / ARCHIVES[panel]
    frozen = json.loads((root / "freeze.json").read_bytes())
    grid = json.loads(checked(root / "grid.json", frozen["grid.json"]))
    logs = json.loads(checked(root / "trace.json", frozen["trace.json"]))
    if len(logs) != len(grid) or {r["source_sha"] for r in logs} != grid.keys():
        raise ValueError("coverage")
    for r in logs:
        d = r["source_sha"]
        c = grid[d]["case"]
        if c["source_sha"] != d or c["label"] != r["case"]:
            raise ValueError("mask identity")
        # Strip everything except the previously frozen order, IDs and initial scores.
        starts = [dict(index=a["index"], radial=a["radial"]) for a in r["attempts"]]
        yield c, starts, root / "starts" / d


def step(c, source, start, path):
    (target,) = c["targets"]
    site = tuple(target["site"])
    data = path.read_bytes()
    atoms = inventory(data)
    pose = {n: xyz(atoms[*site, n]) for n in light.NAMES}
    verify_stage(c, source, pose, data)
    fit = light.optimize(data, site)
    output = fit.pop("output")
    candidate = fit["candidate"]
    verify_stage(c, source, candidate, output)
    issues = fit["issues"]
    issues.extend(audit(str(path), "ARG", "ARG", site, candidate))
    plane = offset(candidate)
    if plane > 0.4:
        issues.append("plane")
    gap = image_gap(source, output, {(*site, n) for n in light.NAMES})
    if not gap > 0:
        issues.append("images")
    if not issues:
        fit["score"] = start["radial"] - 4 * fit["after"]
    return dict(
        start,
        **fit,
        plane_A=plane,
        gap_A="inf" if math.isinf(gap) else gap,
        start_sha=sha(data),
        output_sha=sha(output),
    )


def freeze(root):
    root.mkdir()
    hashes = {
        str(p): sha(p.read_bytes()) for p in map(Path, [__file__, light.__file__, joint.__file__])
    }
    joint.save(root / "rule.json", dict(rule=RULE, hashes=hashes, panel=str(root / "cache")))
    grid, logs, picks = {}, {}, []
    for panel, count in zip(ARCHIVES, (18, 10, 6), strict=True):
        cases = list(sources(panel))
        if len(cases) != count:
            raise ValueError("incomplete panel")
        for case, starts, folder in cases:
            d = case["source_sha"]
            if d in grid:
                raise ValueError("repeated mask")
            source = checked(case["input"], d)
            validate_frame(source)
            blind = {k: case[k] for k in ("targets", "source_sha", "input")}
            attempts = [step(blind, source, s, folder / (s["index"] + ".pdb")) for s in starts]
            best = max(
                (a for a in attempts if not a["issues"]), key=lambda a: a["score"], default=None
            )
            i = best["index"] if best else ""
            row = dict(
                case=case["label"], source_sha=d, index=i, refusal="" if best else "all refused"
            )
            logs[d] = dict(row, panel=panel, attempts=attempts)
            verify_pick(dict(attempts=starts), logs[d])
            picks.append(row)
            grid[d] = dict(
                case=case,
                poses={i: best["candidate"]} if best else {},
                first=int(i) if i else None,
                spread=[],
            )
    joint.save(root / "trace.json", list(logs.values()))
    joint.save(root / "grid.json", grid)
    write(root / "picks.csv", picks)
    joint.save(
        root / "freeze.json",
        {
            n: sha((root / n).read_bytes())
            for n in ("rule.json", "grid.json", "trace.json", "picks.csv")
        },
    )


def replay(root):
    frozen = json.loads((root / "freeze.json").read_bytes())
    logs = json.loads(checked(root / "trace.json", frozen["trace.json"]))
    for log in logs:
        if not log["index"]:
            continue
        (chosen,) = [a for a in log["attempts"] if a["index"] == log["index"]]
        panel = log["panel"]
        for folder in (ARCHIVES[panel], PANELS[panel][0], "joint-starts-01"):
            for path in (Path("tmp") / folder / log["case"]).glob("*/input.pdb"):
                if (
                    sha(path.read_bytes()) == chosen["output_sha"]
                    and (path.parent / "shared-heavy/prepared.pdb").is_file()
                ):
                    dest = root / "cache" / log["case"] / path.parent.name
                    dest.parent.mkdir(parents=True, exist_ok=True)
                    dest.symlink_to(path.parent.resolve(), target_is_directory=True)
                    break
            else:
                continue
            break
    joint.replay(root, PROBE)


def report(root, out):
    logs = json.loads((root / "trace.json").read_bytes())
    grid = json.loads((root / "grid.json").read_bytes())
    previous = read(Path("docs/research/arg-joint-fit-2026-12-22.csv"))
    old = {r["source_sha"]: r for r in previous}
    rows = read(root / "reconciled.csv")
    metrics = json.loads((root / "results.json").read_bytes())
    if len(rows) != 34 or {r["source_sha"] for r in rows} != old.keys():
        raise ValueError("incomplete readback")
    for log, r, m in zip(logs, rows, metrics, strict=True):
        d = r["source_sha"]
        if any(a[k] != r[k] for a in (log, m) for k in ("source_sha", "index", "case")):
            raise ValueError("identity drift")
        r.update(
            panel=log["panel"],
            radial_index=old[d]["prior_index"],
            joint_index=old[d]["index"],
            attempts=";".join(
                f"{a['index']}:{','.join(a['issues']) or 'pass'}" for a in log["attempts"]
            ),
        )
        if r.get("pdb_sha"):
            p = root / "optimized" / d / "prepared.pdb"
            c = grid[d]["case"]
            checked(p.with_suffix(".dat"), r["dat_sha"])
            admitted(
                checked(p, m["optimized_sha"]),
                checked(c["input"], d),
                c["targets"][0],
                DatRecord.load(p.with_suffix(".dat")),
            )
            r.update(
                opt_sha=m["optimized_sha"],
                opt_failed=";".join(m["failed"]),
                opt_wide=m["expanded"],
                opt_site=int(m["site"]),
                opt_quality=int(m["passed"]),
                opt_plane=m["metrics"]["side_NH_plane_max_A"],
            )
    write(out, rows)


if __name__ == "__main__":
    mode, *args = sys.argv[1:]
    {"freeze": freeze, "replay": replay, "report": report}[mode](*map(Path, args))
