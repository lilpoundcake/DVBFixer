"""Private expanded-grid support ranking with a crystal-image steric control."""

import argparse
import csv
import itertools
import json
import math
import shutil
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import gemmi
import numpy as np
from scipy.spatial.distance import cdist

from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
from dvbfixer.diagnose.geometry import VDW_RADII_ANGSTROM
from dvbfixer.ffutils.dat import DatRecord
from scripts.chemical_reconstruction_backbone_file import insert_atoms
from scripts.probe_long_rotamer_availability import enumerate_poses
from scripts.probe_matched_coverage import SWAP, evaluate
from scripts.probe_public_branch_panel import key, records, sha, xyz
from scripts.probe_shared_heavy_panel import execute
from scripts.readback_matched_coverage import readback


def xray_cell(source):
    headers = [l for l in source.splitlines() if l.startswith(b"CRYST1")]
    return (
        len(headers) == 1
        and any(l.startswith(b"EXPDTA") and b"X-RAY DIFFRACTION" in l for l in source.splitlines())
        and min(float(headers[0][i : i + 9]) for i in (6, 15, 24)) > 1
    )


def crystal_images(source, center, radius):
    """Observed heavy atoms only. Enumerate translations from reciprocal bounds."""
    (header,) = [l for l in source.splitlines() if l.startswith(b"CRYST1")]
    cell = gemmi.UnitCell(
        *(
            float(header[a:b])
            for a, b in ((6, 15), (15, 24), (24, 33), (33, 40), (40, 47), (47, 54))
        )
    )
    group = gemmi.SpaceGroup(header[55:66].decode().strip())
    orth = np.array(cell.orth.mat.tolist())
    frac = np.linalg.inv(orth)
    lines = [l for l in records(source) if l[76:78].strip() not in (b"H", b"D")]
    atoms = np.array([xyz(l) for l in lines]) @ frac.T
    sizes = np.array([VDW_RADII_ANGSTROM[l[76:78].decode().strip()] for l in lines])
    reach = np.linalg.norm(frac, axis=1) * radius
    for op in group.operations():
        delta = atoms @ (np.array(op.rot) / op.DEN).T + np.array(op.tran) / op.DEN - frac @ center
        bounds = [
            range(math.ceil(-r - x.max()), math.floor(r - x.min()) + 1)
            for r, x in zip(reach, delta.T, strict=True)
        ]
        for shift in itertools.product(*bounds):
            if op.triplet() == "x,y,z" and shift == (0, 0, 0):
                continue
            image = (delta + shift) @ orth.T
            keep = np.linalg.norm(image, axis=1) <= radius
            if keep.any():
                yield image[keep] + center, sizes[keep]


def support(points, names, residue):
    """Unit weight per pose; kernel scale 1 Å, minimum over equivalent labels."""
    swap = {a: b for x, y in SWAP.get(residue, []) for a, b in ((x, y), (y, x))}
    other = points[:, [names.index(swap.get(n, n)) for n in names]]
    flat = points.reshape(len(points), -1)
    d = np.minimum(cdist(flat, flat), cdist(flat, other.reshape(flat.shape)))
    return np.exp(-((d / math.sqrt(len(names))) ** 3))


def choose(source, target, poses):
    names = target["names"]
    points = np.array([[pose[n] for n in names] for pose in poses])
    weights = support(points, names, target["res"])
    plain = int(weights.sum(axis=1).argmax())
    if not xray_cell(source):
        return plain, None, None
    (cb,) = [xyz(l) for l in records(source) if key(l) == (*target["site"], "CB")]
    center = np.array(cb)
    sizes = np.array([VDW_RADII_ANGSTROM[n[0]] for n in names])
    radius = (
        np.linalg.norm(points - center, axis=2).max()
        + sizes.max()
        + max(VDW_RADII_ANGSTROM.values())
    )
    ok = np.ones(len(poses), dtype=bool)
    for image, radii in crystal_images(source, center, radius):
        distances = cdist(points.reshape(-1, 3), image).reshape(len(poses), len(names), -1)
        ok &= (distances > sizes[:, None] + radii - 0.9).all(axis=(1, 2))
    crystal = int(np.where(ok, weights[:, ok].sum(axis=1), -1).argmax()) if ok.any() else None
    return plain, crystal, int(ok.sum())


def staged_bytes(case, source, pose):
    (target,) = case["targets"]
    site = tuple(target["site"])
    lines, atoms = _parse_source(source)
    group = [a for a in atoms if (a.chain_id, a.sequence_number, a.insertion_code) == site]
    return insert_atoms(lines, atoms, group, pose)


def stage(case, source, pose, folder):
    (target,) = case["targets"]
    site = tuple(target["site"])
    folder.mkdir(parents=True)
    path = folder / "input.pdb"
    path.write_bytes(staged_bytes(case, source, pose))
    ownership = DatRecord(description="Private frozen heavy-grid selection")
    for n in sorted(pose):
        ownership.added_atoms.append(
            dict(
                chain=site[0],
                resid=site[1],
                icode=site[2],
                atom=n,
                resname=target["res"],
                element=n[0],
            )
        )
    ownership.save(path.with_suffix(".dat"), verbose=False)
    return path


def main(panel, out, extra, *, extra_only=False, before_scoring=None):
    if extra_only and not extra:
        raise ValueError("no external selections provided")
    if {"support", "crystal"} & extra.keys():
        raise ValueError("cannot replace predefined ranking controls")
    out.mkdir()
    jobs = {}
    choices = []
    for case in json.loads((panel / "plan.json").read_bytes()):
        label = case["label"]
        source = Path(case["input"]).read_bytes()
        if sha(source) != case["source_sha"]:
            raise ValueError("mask changed")
        (target,) = case["targets"]
        if not (panel / label / "shared-heavy/prepared.pdb").exists():
            raise ValueError(f"{label}: no published grid start")
        start = (panel / label / "shared-heavy/prepared.pdb").read_bytes()
        heavy = out / (label + ".pdb")
        heavy.write_bytes(
            b"".join(
                l
                for l in start.splitlines(True)
                if not (l.startswith((b"ATOM  ", b"HETATM")) and l[76:78].strip() in (b"H", b"D"))
            )
        )
        poses = {
            i: p for i, (p, ok) in enumerate(enumerate_poses(heavy, target, expand=True)) if ok
        }
        ids = sorted(poses)
        plain, crystal, count = choose(source, target, list(poses.values()))
        picks = (
            {}
            if extra_only
            else {"support": ids[plain], "crystal": ids[crystal] if crystal is not None else None}
        )
        for method, mapping in extra.items():
            picks[method] = mapping[case["source_sha"]]
        for method, i in picks.items():
            choices.append(
                dict(
                    case=label,
                    source_sha=case["source_sha"],
                    method=method,
                    eligible=len(ids),
                    image_clear=count,
                    index=i,
                )
            )
            if i is None or (label, i) in jobs:
                continue
            path = stage(case, source, poses[i], out / label / str(i))
            jobs[label, i] = (case, path)
    (out / "blind.json").write_text(json.dumps(choices, indent=2))
    with ThreadPoolExecutor(3) as pool:
        list(
            pool.map(
                execute,
                [dict(input=str(path), targets=case["targets"]) for case, path in jobs.values()],
            )
        )
    if before_scoring is not None:
        before_scoring()
    for row in choices:
        if row["index"] is None:
            row["published"] = "False"
            row["reason"] = "no X-ray cell" if row["image_clear"] is None else "no selection"
            continue
        case, path = jobs[row["case"], row["index"]]
        # Audit against the original masked file, including upstream heavy ownership.
        original = path.parent / "masked.pdb"
        if not original.exists():
            shutil.copyfile(case["input"], original)
        audit_case = dict(case, input=str(original))
        checked = {k: str(v) for k, v in evaluate(audit_case, "shared-heavy").items()}
        readback(audit_case, checked)
        row.update(checked)
        if row["published"] == "True":
            saved = (path.parent / "shared-heavy/prepared.pdb").read_bytes()
            coords = {key(l): xyz(l) for l in records(saved)}
            if any(coords.get(key(l)) != xyz(l) for l in records(path.read_bytes())):
                raise ValueError("selected heavy coordinates changed")
    with (out / "verified.csv").open("x") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=dict.fromkeys(k for row in choices for k in row), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(choices)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--extra", type=Path, help="JSON method -> source SHA -> grid index")
    parser.add_argument("--extra-only", action="store_true")
    args = parser.parse_args()
    main(
        args.panel.resolve(),
        args.out.resolve(),
        json.loads(args.extra.read_bytes()) if args.extra else {},
        extra_only=args.extra_only,
    )
