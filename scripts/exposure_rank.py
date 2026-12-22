"""Private corrected ARG pilot. Run freeze ROOT, then score ROOT."""

import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

from scripts.next_arg_images import panels
from scripts.pilot_contacts import EDGES, atoms, features
from scripts.probe_arg_coverage import NAMES
from scripts.probe_grid_strict import inventory, sha, xyz
from scripts.trial_arg_combined import TRAIN, TRAIN_SHA, checked
from scripts.trial_transfer import write

RULE = """For each target atom class subtract the null mean weight per <5 A
contact. Null mass = frozen training 5-7 A count by neighbor type times
shell volume below 5 A. Keep 5-7 A weight zero. Maximize sum; ties lowest
numeric pose ID. All corrected poses, no filtering. Compare within-case
Spearman scores vs contact count and vs negative symmetric RMSD, rank of
minimum RMSD and first <=1 A hit, selected RMSD and lost/gained hits."""

# Reconstructed from TRAIN's hash-bound sites. Verify against all weights at freeze.
OUTER = np.array([
    [6145, 1835, 1134, 276, 214, 45, 568],
    [2126, 640, 403, 97, 112, 15, 303],
    [6366, 1839, 1314, 305, 325, 51, 966],
])


def centered(weights):
    w = np.array(weights, dtype=float, copy=True)
    if w.shape != (3, 7, 7) or not np.isfinite(w).all() or w[..., -1].any():
        raise ValueError("invalid radial weights")
    mass = OUTER[..., None] * np.diff(np.array(EDGES[:-1]) ** 3)
    mean = (mass * w[..., :-1]).sum((1, 2)) / mass.sum((1, 2))
    w[..., :-1] -= mean[:, None, None]
    return w


def _counts(points, source, site):
    points = np.asarray(points, dtype=float)
    if points.shape[1:] != (6, 3) or not np.isfinite(points).all():
        raise ValueError("expected finite (n,6,3) coordinates")
    return features(points, atoms(source), tuple(site))


def exposure_scores(points, source, site, weights) -> np.ndarray:
    """Higher is better. Points in NAMES order (Å), masked PDB bytes, exact site."""
    return (_counts(points, source, site) * centered(weights)).sum((1, 2, 3))


def training_weights():
    data = json.loads(checked(TRAIN, TRAIN_SHA))
    if data["edges"] != EDGES:
        raise ValueError("changed radial bins")
    counts = np.zeros((3, 7, 7))
    for row in data["training"]:
        if "sites" in row:
            env = atoms(checked(row["path"], row["sha"]))
            for site in row["sites"]:
                points = np.array([[env[*site, n][0] for n in NAMES]])
                counts += features(points, env, tuple(site))[0]
    volumes = np.diff(np.array(EDGES) ** 3)
    expected = OUTER[..., None] * volumes / volumes[-1]
    weights = np.array(data["weights"])
    if not np.array_equal(counts[..., -1], OUTER) or not np.allclose(
        np.log((counts + 5) / (expected + 5)), weights, atol=1e-14, rtol=0
    ):
        raise ValueError("training drift")
    return weights


def choose(case, poses, weights):
    source = checked(case["input"], case["source_sha"])
    (target,) = case["targets"]
    site = tuple(target["site"])
    observed = inventory(source)
    if target["res"] != "ARG" or sorted(target["names"]) != NAMES or any(
        (*site, n) in observed for n in NAMES
    ):
        raise ValueError("expected masked ARG")
    ids = sorted(poses, key=lambda k: int(k.removeprefix("p")))
    points = np.array([[poses[k][n] for n in NAMES] for k in ids])
    counts = _counts(points, source, site)
    radial = (counts * weights).sum((1, 2, 3))
    scores = exposure_scores(points, source, site, weights)
    return dict(
        case=case["label"], source_sha=case["source_sha"], ids=ids,
        grid_sha=sha(points.tobytes()), contacts=counts[..., :-1].sum((1, 2, 3)).tolist(),
        radial=radial.tolist(), exposure=scores.tolist(),
        baseline=ids[radial.argmax()], index=ids[scores.argmax()],
    )


def freeze(root):
    root.mkdir()
    weights = training_weights()
    rows = []
    for panel, case, poses, control in panels():
        row = choose(case, poses, weights)
        if row["baseline"] != control:
            raise ValueError("radial control drift")
        rows.append(dict(panel=panel, **row))
    data = dict(rule=RULE, training=TRAIN_SHA, outer=OUTER.tolist(), rows=rows)
    path = root / "freeze.json"
    path.write_text(json.dumps(data, allow_nan=False))
    (root / "sha").write_text(sha(path.read_bytes()))


def rho(x, y):
    if np.ptp(x) and np.ptp(y):
        return float(spearmanr(x, y).statistic)
    return None


def metrics(scores, contacts, errors):
    order = np.argsort(-np.asarray(scores), kind="stable")
    ranked = errors[order]
    hits = np.flatnonzero(ranked <= 1)
    return dict(rmsd=ranked[0], best_rank=ranked.argmin() + 1,
                hit_rank=hits[0] + 1 if hits.size else None,
                contacts=contacts[order[0]], rho_contacts=rho(scores, contacts),
                rho_accuracy=rho(scores, -errors))


def score(root):
    from scripts.dec22_audit import rmsd

    data = json.loads(checked(root / "freeze.json", (root / "sha").read_text()))
    if data["rule"] != RULE or data["training"] != TRAIN_SHA:
        raise ValueError("changed rule")
    rows = []
    for r, (panel, case, poses, control) in zip(data["rows"], panels(), strict=True):
        points = np.array([[poses[k][n] for n in NAMES] for k in r["ids"]])
        if (panel, case["source_sha"], control, sha(points.tobytes())) != (
            r["panel"], r["source_sha"], r["baseline"], r["grid_sha"]
        ):
            raise ValueError("panel drift")
        parent = inventory(checked(case["parent"], case["parent_sha"]))
        site = case["targets"][0]["site"]
        ref = {n: xyz(parent[*site, n]) for n in NAMES}
        errors = np.array([rmsd(poses[k], ref) for k in r["ids"]])
        row = dict(panel=panel, case=r["case"], n=len(errors), best=errors.min(),
                   baseline=control, index=r["index"])
        for method in ("radial", "exposure"):
            result = metrics(r[method], r["contacts"], errors)
            row.update({f"{method}_{k}": v for k, v in result.items()})
        row["delta"] = row["exposure_rmsd"] - row["radial_rmsd"]
        rows.append(row)
    write(root / "comparison.csv", rows)


if __name__ == "__main__":
    {"freeze": freeze, "score": score}[sys.argv[1]](Path(sys.argv[2]))
