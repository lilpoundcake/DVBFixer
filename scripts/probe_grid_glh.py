"""Private post-protonation GLH test on an owned after-CB mask."""

import argparse
import json
import math
import shutil
from pathlib import Path

import numpy as np

from dvbfixer.ffutils.dat import DatRecord
from scripts.chemical_reconstruction_geometry_comparison import audit, authority
from scripts.probe_crystal_colony import stage
from scripts.probe_h_ranked_rotamers import baseline_readback
from scripts.probe_matched_coverage import evaluate
from scripts.probe_public_branch_panel import key, records, sha, xyz
from scripts.probe_shared_heavy_panel import execute
from scripts.readback_matched_coverage import readback


def correct(points, site, owned):
    """Keep the original CD–OE2 direction. Never exchange protonated OE2 with OE1."""
    if (*site, "OE2") not in owned:
        raise ValueError("OE2 is not generated")
    graph = authority("GLU", "GLH", *site).state.graph
    (bond,) = [b for b in graph.bonds if {b.atom1, b.atom2} == {"CD", "OE2"}]
    center = np.asarray(points["CD"])
    direction = np.subtract(points["OE2"], center)
    length = float(np.linalg.norm(direction))
    if not math.isfinite(length) or length <= 0:
        raise ValueError("invalid CD-OE2 direction")
    change = bond.ideal_length - length
    if not 0.1 < change <= 0.15:
        raise ValueError("outside declared short-bond experiment")
    return dict(points, OE2=tuple(np.round(center + direction * (bond.ideal_length / length), 3)))


def run(case, out):
    source = Path(case["input"])
    original = source.read_bytes()
    (target,) = case["targets"]
    site = tuple(target["site"])
    if (
        sha(original) != case["source_sha"]
        or target["res"] != "GLU"
        or set(target["names"]) != {"CG", "CD", "OE1", "OE2"}
    ):
        raise ValueError("expected an exact after-CB GLU mask")
    path = source.parent / "shared-heavy/prepared.pdb"
    before = baseline_readback(path, original, target, expected_state="GLH")
    coords = {key(l): xyz(l) for l in records(path.read_bytes())}
    points = {n: coords[(*site, n)] for n in target["names"]}
    if [k for k, v in before.items() if not v] != ["geometry"] or audit(
        str(path), "GLU", "GLH", site, points
    ) != ["bond"]:
        raise ValueError("requires isolated GLH bond failure")
    proposal = correct(points, site, DatRecord.load(path.with_suffix(".dat")).added_keys())
    inp = stage(case, original, proposal, out)
    execute(dict(input=str(inp), targets=[target]))
    saved = out / "shared-heavy/prepared.pdb"
    after = baseline_readback(saved, original, target, expected_state="GLH")
    heavy = {key(l): xyz(l) for l in records(saved.read_bytes())}
    after["unchanged_proposal"] = all(
        heavy.get(key(l)) == xyz(l) for l in records(inp.read_bytes())
    )
    report = dict(
        case=case["label"],
        source_sha=case["source_sha"],
        before=before,
        after=after,
        original_distance=math.dist(points["CD"], points["OE2"]),
        final_distance=math.dist(heavy[*site, "CD"], heavy[*site, "OE2"]),
        selected=all(after.values()),
        pdb_sha=sha(saved.read_bytes()),
        dat_sha=sha(saved.with_suffix(".dat").read_bytes()),
    )
    (out / "blind.json").write_text(json.dumps(report, indent=2))
    masked = out / "masked.pdb"
    shutil.copyfile(source, masked)
    check = dict(case, input=str(masked))
    row = {k: str(v) for k, v in evaluate(check, "shared-heavy").items()}
    readback(check, row)
    # The standard benchmark uses a deprotonated target. Keep its findings
    # separate from the state-specific audit and report exact-name error.
    report.update(
        exact_rmsd=float(row["rmsd"]),
        target_state=row["target_state"],
        target_heavy_edges=row["target_heavy_edges"],
        target_stereo=row["target_stereo"],
        global_D=row["global_D"],
        default_local=row["local"],
    )
    (out / "result.json").write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=Path)
    parser.add_argument("label")
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    (case,) = [
        c for c in json.loads((args.panel / "plan.json").read_bytes()) if c["label"] == args.label
    ]
    run(case, args.out.resolve())
