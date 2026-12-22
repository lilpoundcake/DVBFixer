"""Private post-selection ARG experiment; run `freeze OUT`, then `score OUT`."""

import json
import sys
from pathlib import Path
from shutil import copyfile
from statistics import median
from unittest.mock import patch

import numpy as np

from dvbfixer.ffutils.dat import DatRecord
from scripts import chemical_reconstruction_geometry_rescue as rescue
from scripts import dec22_partial as partial
from scripts.chemical_reconstruction_backbone_file import verify_backbone
from scripts.chemical_reconstruction_geometry_comparison import topology
from scripts.probe_public_branch_panel import key

ACTIVE = (("CD",), ("NH1", "NH2"))
HEAD = ("NE", "CZ", "NH1", "NH2")
SIGMA = 0.025  # Å; same residual scale as the existing plane term


def plane(pose):
    head = np.array([pose[n] for n in HEAD])
    center = head.mean(axis=0)
    _, s, axes = np.linalg.svd(head - center)
    if s[1] - s[2] < 1e-8:
        raise ValueError("ambiguous head plane")
    return center, axes[-1]


def distance(pose, reference):
    center, normal = plane(pose)
    # SVD sign is arbitrary; hold it continuous for numerical derivatives.
    if normal @ reference < 0:
        normal = -normal
    return float((pose["CD"] - center) @ normal)


def optimize(path, site, names):
    coords, elements, adjacency = topology(str(path))
    mobile = sorted(names)
    fixed = {k: v for k, v in coords.items() if k[:3] != site or k[-1] not in names}
    pose = {n: coords[*site, n] for n in (*HEAD, "CD")}
    start = {n: pose[n] for n in mobile}
    reference = plane(pose)[1]
    solve = rescue.least_squares

    def augmented(residual, x, **kwargs):
        np.testing.assert_array_equal(x, np.array(list(start.values())).ravel())

        def objective(flat):
            trial = pose | dict(zip(mobile, flat.reshape(-1, 3), strict=True))
            return np.append(residual(flat), distance(trial, reference) / SIGMA)

        return solve(objective, x, **kwargs)

    # Single-process serial replay. The stock solver, bounds and residuals stay intact.
    with patch.object(rescue, "least_squares", augmented):
        return rescue.regularize(fixed, elements, adjacency, "ARG", "ARG", site, start)


def rewrite(data, site, points):
    lines = []
    for line in data.splitlines(True):
        if line.startswith((b"ATOM  ", b"HETATM")):
            atom = key(line)
            if atom[:3] == site and atom[-1] in points:
                xyz = b"".join(f"{v:8.3f}".encode() for v in points[atom[-1]])
                if len(xyz) != 24:
                    raise ValueError("PDB field overflow")
                line = line[:30] + xyz + line[54:]
        lines.append(line)
    return b"".join(lines)


def select(row, dest):
    source = Path(row["folder"])
    dest.mkdir(parents=True)
    for filename in ("snapshot.pdb", "mask.json", "candidate.dat"):
        copyfile(source / filename, dest / filename)
    baseline = source / "candidate.pdb"
    data = baseline.read_bytes()
    snapshot = (dest / "snapshot.pdb").read_bytes()
    record = DatRecord.load(dest / "candidate.dat")
    site, names = tuple(row["site"]), tuple(row["names"])
    expected = {(*site, n) for n in names}
    if partial.sha(snapshot) != row["snapshot_sha"]:
        raise ValueError("source changed")
    partial.audit(snapshot, data, record, expected)
    verify_backbone(baseline, record)
    selected = data
    details = dict(action="unchanged")
    if names in ACTIVE:
        proposal = dest / "proposal.pdb"
        try:
            points = optimize(baseline, site, names)
            trial = rewrite(data, site, points)
            proposal.write_bytes(trial)
            partial.audit(snapshot, trial, record, expected)
            verify_backbone(proposal, record)
        except (ValueError, np.linalg.LinAlgError) as exc:
            details = dict(action="fallback", reason=str(exc),
                           stage="audit" if proposal.exists() else "optimization")
        else:
            selected = trial
            details = dict(action="optimized")
    (dest / "candidate.pdb").write_bytes(selected)
    return dict(row, folder=str(dest), arm="soft", **details)


def digest(row):
    return {f: partial.sha((Path(row["folder"]) / f).read_bytes())
            for f in ("snapshot.pdb", "mask.json", "candidate.pdb", "candidate.dat")}


def freeze(out):
    out.mkdir()
    rows = [r for r in json.loads(Path("tmp/dec22-partial/decisions.json").read_bytes())
            if r["arm"] == "shared"]
    if (len(rows) != 25 or any(r["status"] != "accepted" for r in rows)
            or len({r["label"] for r in rows}) != 5
            or {(r["label"], tuple(r["names"])) for r in rows}
            != {(r["label"], m) for r in rows for m in partial.MASKS}):
        raise ValueError("expected complete frozen shared panel")
    for row in rows:
        row["digests"] = digest(row)
    partial.save(out / "plan.json", dict(active=ACTIVE, sigma=SIGMA, shared=rows,
                 script_sha=partial.sha(Path(__file__).read_bytes())))
    pairs = []
    for row in rows:
        trial = select(row, out / row["label"] / "+".join(row["names"]))
        trial["digests"] = digest(trial)
        pairs.extend((row, trial))
    partial.save(out / "frozen.json", pairs)


def score(out):
    rows = json.loads((out / "frozen.json").read_bytes())
    plan = json.loads((out / "plan.json").read_bytes())
    if (plan["script_sha"] != partial.sha(Path(__file__).read_bytes())
            or rows[::2] != plan["shared"] or any(digest(r) != r["digests"] for r in rows)):
        raise ValueError("frozen arm changed")
    for row in rows:
        partial.score(row)
        if "swapped_rmsd" in row:
            row["symmetric_rmsd"] = min(row["rmsd"], row["swapped_rmsd"])
    partial.save(out / "results.json", rows)
    summary = {}
    for names in partial.MASKS:
        table = summary["+".join(names)] = {}
        for arm in ("shared", "soft"):
            group = [r for r in rows if r["arm"] == arm and tuple(r["names"]) == names]
            table[arm] = {field: dict(median=median(r[field] for r in group),
                                      maximum=max(r[field] for r in group))
                          for field in ("rmsd", "symmetric_rmsd", "cd_offset") if field in group[0]}
            if arm == "soft":
                table[arm]["actions"] = [r["action"] for r in group]
    partial.save(out / "summary.json", summary)


if __name__ == "__main__":
    {"freeze": freeze, "score": score}[sys.argv[1]](Path(sys.argv[2]))
