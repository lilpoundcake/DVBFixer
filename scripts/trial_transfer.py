"""Private transfer replay. Rank masked proposals before reading native coordinates."""

import csv
import json
import sys
from pathlib import Path

import gemmi
import numpy as np

from dvbfixer.ffutils.dat import DatRecord
from scripts import pilot_arg_crosscheck, pilot_arg_probe, pilot_arg_readback
from scripts.chemical_reconstruction_geometry_comparison import audit, topology
from scripts.pilot_contacts import EDGES, atoms, features, related, sequences
from scripts.probe_arg_coverage import NAMES, clear_indices, errors, freeze
from scripts.probe_grid_strict import checked_start, hydrogen_bonds, image_gap, inventory, sha, xyz
from scripts.probe_h_ranked_rotamers import baseline_readback
from scripts.probe_variant_ownership import declared_names
from scripts.trial_arg_combined import TRAIN_SHA, checked, select
from scripts.trial_plane_grid import correct

TRAINING = Path("docs/research/arg-pilot-training-2026-12-21.json")


def write(path, rows):
    with path.open("x") as stream:
        w = csv.DictWriter(
            stream, fieldnames=dict.fromkeys(k for row in rows for k in row), lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)


def validate_frame(source):
    (header,) = [l for l in source.splitlines() if l.startswith(b"CRYST1")]
    cell = gemmi.UnitCell(
        *(
            float(header[a:b])
            for a, b in ((6, 15), (15, 24), (24, 33), (33, 40), (40, 47), (47, 54))
        )
    )
    scale = np.array(
        [list(map(float, l.split()[1:])) for l in source.splitlines() if l.startswith(b"SCALE")]
    )
    if (
        scale.shape != (3, 4)
        or np.any(scale[:, 3])
        or not np.allclose(scale[:, :3], cell.frac.mat.tolist(), atol=1e-6, rtol=0)
    ):
        raise ValueError("unverified crystallographic frame")


def corrected(points, source, heavy, base, site):
    valid = {}
    for i, coords in enumerate(points):
        pose = dict(zip(NAMES, coords.tolist(), strict=True))
        pose, before, after = correct(pose)
        if before > 0.4 and after > 0.01:
            continue
        if not audit(str(heavy), "ARG", "ARG", site, pose):
            valid[i] = pose
    if not valid:
        return {}
    coords = np.array([[p[n] for n in NAMES] for p in valid.values()])
    ids = list(valid)
    return {ids[j]: valid[ids[j]] for j in clear_indices(source, coords, base, site)}


def radial(poses, source, site, weights):
    if not poses:
        return None
    ids = sorted(poses)
    coords = np.array([[poses[i][n] for n in NAMES] for i in ids])
    scores = (features(coords, atoms(source), site) * weights).sum(axis=(1, 2, 3))
    if not np.isfinite(scores).all():
        raise ValueError("nonfinite score")
    return ids[int(scores.argmax())]


def sequence_flags(training, cases, development=()):
    pool = {r["pdb"]: sequences(checked(r["path"], r["sha"])) for r in training if r.get("sites")}
    for previous in development:
        pool[previous["label"]] = sequences(checked(previous["input"], previous["source_sha"]))
    for case in cases:
        seq = sequences(checked(case["input"], case["source_sha"]))
        hits = [
            label
            for label, other in pool.items()
            if any(related(a, b) for a in seq.values() for b in other.values())
        ]
        yield dict(case=case["label"], related=";".join(hits))
        pool[case["label"]] = seq


def choose(panel, grid, root, *, extra_cases=(), keep_fixed=False):
    root.mkdir()
    training = json.loads(checked(TRAINING, TRAIN_SHA))
    if training["edges"] != EDGES:
        raise ValueError("changed radial bins")
    weights = np.array(training["weights"])
    data = {}
    choices = []
    cases = json.loads((panel / "plan.json").read_bytes())
    development = json.loads(Path("tmp/rank-h-01/grid.json").read_bytes())
    write(
        root / "sequence.csv",
        list(
            sequence_flags(
                training["training"],
                cases,
                [*(v["case"] for v in development.values()), *extra_cases],
            )
        ),
    )
    for case in cases:
        (target,) = case["targets"]
        if target["res"] != "ARG":
            continue
        site = tuple(target["site"])
        digest = case["source_sha"]
        if digest in data:
            raise ValueError("duplicate mask")
        data[digest] = dict(case=case, poses={})
        try:
            source, _, heavy, _, base, _ = checked_start(panel, grid, case)
            validate_frame(source)
        except (FileNotFoundError, ValueError) as exc:
            if isinstance(exc, ValueError) and str(exc) != "unverified crystallographic frame":
                raise
            for method in ("support", "radial", "planar", "combined"):
                choices.append(
                    dict(
                        case=case["label"],
                        source_sha=digest,
                        method=method,
                        index="",
                        refusal="missing start" if isinstance(exc, FileNotFoundError) else str(exc),
                    )
                )
            continue
        points, pools = freeze(panel, grid, case)
        raw = {i: dict(zip(NAMES, points[i].tolist(), strict=True)) for i in pools["clear"]}
        fixed = corrected(points, source, heavy, base, site)
        available = {str(i): p for i, p in raw.items()}
        mapping = {}
        for i, p in fixed.items():
            idx = str(i) if raw.get(i) == p else f"p{i}"
            available[idx] = p
            mapping[i] = idx
        data[digest] = dict(case=case, poses=available)
        if keep_fixed:
            data[digest]["corrected"] = mapping
        result = select(dict(case=case, poses={str(i): p for i, p in fixed.items()}), weights)
        selected = {
            "support": pools["top"][0] if pools["top"] else None,
            "radial": radial(raw, source, site, weights),
            "planar": radial(fixed, source, site, weights),
            "combined": result["index"],
        }
        for method, i in selected.items():
            idx = "" if i is None else mapping[i] if method in {"planar", "combined"} else str(i)
            choices.append(
                dict(
                    case=case["label"],
                    source_sha=digest,
                    method=method,
                    index=idx,
                    raw_count=len(raw),
                    corrected_count=len(fixed),
                    refusal=(
                        result["refusal"]
                        if method == "combined"
                        else "no clear pose"
                        if i is None
                        else ""
                    ),
                )
            )
    (root / "grid.json").write_text(json.dumps(data))
    write(root / "choices.csv", choices)


def control(root, case, method):
    label = case["label"]
    row = dict(case=label, method=method, source_sha=case["source_sha"], index=method)
    folder = Path(case["input"]).parent / method
    path = folder / "prepared.pdb"
    if not path.exists() or json.loads((folder / "execution.json").read_bytes())["rc"] != 0:
        return dict(row, failed="unpublished")
    dest = root / label / method
    dest.mkdir(parents=True)
    (dest / "shared-heavy").symlink_to(folder.resolve(), target_is_directory=True)
    (target,) = case["targets"]
    site = tuple(target["site"])
    mask = {(*site, n) for n in NAMES}
    source = Path(case["input"]).read_bytes()
    parent = Path(case["parent"]).read_bytes()
    if sha(source) != case["source_sha"] or sha(parent) != case["parent_sha"]:
        raise ValueError("control input changed")
    raw = path.read_bytes()
    dat = path.with_suffix(".dat")
    checks = baseline_readback(path, source, target)
    record = DatRecord.load(dat)
    row["variant_entries"], checks["metadata"] = declared_names(raw, record)
    checks["hydrogen_bonds"] = hydrogen_bonds(*topology(str(path)))
    checks["images"] = image_gap(source, raw, mask) > 0
    observed, ref = inventory(raw), inventory(parent)
    score = errors(
        np.array([[xyz(observed[*site, n]) for n in NAMES]]),
        np.array([xyz(ref[*site, n]) for n in NAMES]),
    )[0]
    return dict(
        row,
        failed=";".join(k for k, v in checks.items() if not v),
        pdb_sha=sha(raw),
        dat_sha=sha(dat.read_bytes()),
        sym_rmsd=score,
    )


def replay(root, probe):
    with (root / "choices.csv").open() as f:
        rows = list(csv.DictReader(f))
    tables = []
    for method in dict.fromkeys(r["method"] for r in rows):
        picks = root / f"{method}-picks.csv"
        write(picks, [r for r in rows if r["method"] == method])
        pilot_arg_readback.run(root, method, picks)
        tables.append(root / f"{method}.csv")
    panels = json.loads((root / "grid.json").read_bytes())
    controls = [
        control(root, p["case"], arm) for p in panels.values() for arm in ("shared-heavy", "legacy")
    ]
    write(root / "controls.csv", controls)
    pilot_arg_probe.main(root, probe, [*tables, root / "controls.csv"])
    pilot_arg_crosscheck.main(root, probe)


if __name__ == "__main__":
    if sys.argv[1] == "choose":
        choose(*map(Path, sys.argv[2:]))
    else:
        replay(Path(sys.argv[1]), Path(sys.argv[2]))
