"""Private next-candidate control for crystal contacts missed by an earlier selection."""

import json
import sys
from pathlib import Path

import numpy as np

from dvbfixer.ffutils.dat import DatRecord
from scripts.chemical_reconstruction_geometry_comparison import topology
from scripts.probe_crystal_colony import main as materialize
from scripts.probe_crystal_colony import support, xray_cell
from scripts.probe_grid_strict import (
    check_pose,
    checked_start,
    hydrogen_bonds,
    image_gap,
    ownership,
    verify_stage,
)
from scripts.probe_h_ranked_rotamers import baseline_readback
from scripts.probe_long_rotamer_availability import enumerate_poses
from scripts.probe_public_branch_panel import key, records, sha


def retry(panel, grid, out, labels):
    out.mkdir()
    subset = out / "subset"
    subset.mkdir()
    cases = [c for c in json.loads((panel / "plan.json").read_bytes()) if c["label"] in labels]
    if len(cases) != len(labels):
        raise ValueError("case list mismatch")
    methods = ["rank1", "rank2", "rank3"]
    picks = {k: {} for k in methods}
    expected = {}
    for c in cases:
        (t,) = c["targets"]
        label = c["label"]
        source, _, heavy, _, _, mask = checked_start(panel, grid, c)
        if sha(source) != c["source_sha"] or not xray_cell(source):
            raise ValueError("invalid masked crystal input")
        (subset / label).symlink_to(panel / label, target_is_directory=True)
        template = {key(l): l for l in records(heavy.read_bytes()) if key(l) in mask}
        poses = {}
        for i, (p, valid) in enumerate(enumerate_poses(heavy, t, expand=True)):
            if not valid:
                continue
            data = b"".join(
                l[:30] + b"".join(f"{v:8.3f}".encode() for v in p[k[-1]]) + l[54:]
                for k, l in template.items()
            )
            if image_gap(source, data, mask) > 0:
                poses[i] = p
        if not poses:
            for method in methods:
                picks[method][c["source_sha"]] = None
            continue
        names = t["names"]
        weights = support(
            np.array([[p[n] for n in names] for p in poses.values()]), names, t["res"]
        )
        order = [list(poses)[j] for j in np.argsort(-weights.sum(axis=1), kind="stable")]
        for pos, method in enumerate(methods):
            idx = order[pos] if pos < len(order) else None
            picks[method][c["source_sha"]] = idx
            if idx is not None:
                expected[label, idx] = poses[idx]
    (subset / "plan.json").write_text(json.dumps(cases, indent=2))
    (out / "picks.json").write_text(json.dumps(picks, indent=2))
    dest = out / "runs"

    def freeze():
        decide(cases, methods, picks, expected, dest, out, grid)

    materialize(subset, dest, picks, extra_only=True, before_scoring=freeze)


def decide(cases, methods, picks, expected, dest, out, grid):
    decisions = {}
    for c in cases:
        label = c["label"]
        (t,) = c["targets"]
        source = Path(c["input"]).read_bytes()
        mask = {(*t["site"], n) for n in t["names"]}
        if (grid / (label + ".pdb")).read_bytes() != (dest / (label + ".pdb")).read_bytes():
            raise ValueError("changed start during retry")
        attempts = {}
        decisions[label] = dict(method=None, attempts=attempts)
        for method in methods:
            idx = picks[method][c["source_sha"]]
            if idx is None:
                attempts[method] = "no candidate"
                continue
            path = dest / label / str(idx) / "shared-heavy/prepared.pdb"
            staged = path.parent.parent / "input.pdb"
            verify_stage(c, source, expected[label, idx], staged.read_bytes())
            if not path.exists():
                attempts[method] = "no output"
                continue
            data = path.read_bytes()
            if not check_pose(data, tuple(t["site"]), expected[label, idx]):
                raise ValueError("changed output")
            checks = baseline_readback(path, source, t)
            checks.update(
                crystal=image_gap(source, data, mask) > 0,
                metadata=ownership(data, DatRecord.load(path.with_suffix(".dat"))),
                hydrogen_bonds=hydrogen_bonds(*topology(str(path))),
            )
            attempts[method] = [k for k, v in checks.items() if not v]
            if not attempts[method] and decisions[label]["method"] is None:
                decisions[label].update(
                    method=method,
                    index=idx,
                    pdb_sha=sha(data),
                    dat_sha=sha(path.with_suffix(".dat").read_bytes()),
                )
    (out / "decisions.json").write_text(json.dumps(decisions, indent=2))
    print(json.dumps(decisions))


if __name__ == "__main__":
    retry(*(Path(p).resolve() for p in sys.argv[1:4]), sys.argv[4:])
