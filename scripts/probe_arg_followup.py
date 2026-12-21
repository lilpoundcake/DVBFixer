"""Private ARG after-CB selection. Only masked data and shared-heavy starts are needed."""

import argparse
import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np

from scripts.research_dunbrack_prior import FLAGS, REVISION, sha, write

AXES = "N CA CB CG CD NE CZ".split()
RULE = (
    "Expanded audited grid; crystal overlap veto >=0.9 A; maximize 1 A crystal "
    "support times joint ARG Dunbrack density (nearest periodic differences, "
    "independent Gaussian axes per component, add 15 degrees SD in quadrature); "
    "lowest original index on ties. No fallback."
)


def select(rows, components):
    angles = np.array([r["chi"] for r in rows])
    density = np.zeros(len(rows))
    for mass, mean, sd in components:
        width = np.hypot(sd, 15)
        delta = (angles - mean + 180) % 360 - 180
        density += mass * np.exp(-0.5 * ((delta / width) ** 2).sum(axis=1)) / width.prod()
    score = density * [r["support"] for r in rows]
    if not np.isfinite(score).all() or score.max() <= 0:
        raise ValueError("invalid joint score")
    return min(r["index"] for r, s in zip(rows, score, strict=True) if s == score.max())


def query(data, out):
    import pyrosetta
    from pyrosetta.rosetta.core.chemical import ChemicalManager, aa_from_name
    from pyrosetta.rosetta.core.pack.dunbrack import RotamerLibrary
    from pyrosetta.rosetta.utility import fixedsizearray1_double_5UL_t

    if REVISION not in pyrosetta.version():
        raise ValueError("unexpected revision")
    pyrosetta.init(FLAGS)
    manager = RotamerLibrary.get_instance()
    if not manager.decide_read_from_binary():
        raise ValueError("installed research binary required")
    residue = ChemicalManager.get_instance().residue_type_set("fa_standard").name_map("ARG")
    for i in range(4):
        if [residue.atom_name(j).strip() for j in residue.chi_atoms(i + 1)] != AXES[i : i + 4]:
            raise ValueError("unexpected ARG convention")
    lib = manager.get_library_by_aa(aa_from_name("ARG"))
    picks = {}
    for digest, item in data.items():
        bb = fixedsizearray1_double_5UL_t()
        bb[1], bb[2] = item["backbone"]
        picks[digest] = select(
            item["rows"],
            (
                (
                    s.probability(),
                    [s.chi_mean()[j] for j in range(1, 5)],
                    [s.chi_sd()[j] for j in range(1, 5)],
                )
                for s in lib.get_all_rotamer_samples(bb)
                if s.probability() > 0
            ),
        )
    write(
        out / "binary.json",
        dict(revision=REVISION, sha256=sha(Path(manager.get_binary_name()).read_bytes())),
    )
    write(out / "indices.json", {"arg_method": picks})


def candidates(source, target, heavy):
    from scipy.spatial.distance import cdist

    from dvbfixer.diagnose.geometry import VDW_RADII_ANGSTROM as radii
    from dvbfixer.diagnose.geometry import signed_dihedral_degrees
    from scripts.probe_crystal_colony import (
        choose,
        crystal_images,
        enumerate_poses,
        key,
        records,
        support,
        xray_cell,
        xyz,
    )

    site = tuple(target["site"])
    names = target["names"]
    atoms = {key(l): np.asarray(xyz(l)) for l in records(source)}
    fixed = {k[-1]: p for k, p in atoms.items() if k[:3] == site}
    if (
        not xray_cell(source)
        or set(names) != set(AXES[3:] + ["NH1", "NH2"])
        or fixed.keys() & set(names)
    ):
        raise ValueError("need X-ray ARG after-CB mask")
    n, ca, c, cb = (fixed[a] for a in ("N", "CA", "C", "CB"))

    def neighbor(name, anchor):
        (point,) = [
            p
            for k, p in atoms.items()
            if k[0] == site[0]
            and k[:3] != site
            and k[-1] == name
            and 1.1 < math.dist(p, anchor) < 1.6
        ]
        return point

    def angle(*points):
        value = signed_dihedral_degrees(*points)
        if value is None:
            raise ValueError("undefined dihedral")
        return value

    backbone = [angle(neighbor("C", n), n, ca, c), angle(n, ca, c, neighbor("N", c))]
    poses = {i: p for i, (p, ok) in enumerate(enumerate_poses(heavy, target, expand=True)) if ok}
    ids = list(poses)
    _, control, count = choose(source, target, list(poses.values()))
    if not count:
        raise ValueError("no image-clear candidate")
    # choose returns only the winning index and count. Recover the full surviving set.
    points = np.array([[p[a] for a in names] for p in poses.values()])
    sizes = np.array([radii[a[0]] for a in names])
    radius = np.linalg.norm(points - cb, axis=2).max() + sizes.max() + max(radii.values())
    keep = np.ones(len(ids), dtype=bool)
    for image, other in crystal_images(source, cb, radius):
        distances = cdist(points.reshape(-1, 3), image).reshape(len(ids), len(names), -1)
        keep &= (distances > sizes[:, None] + other - 0.9).all(axis=(1, 2))
    weights = support(points[keep], names, "ARG").sum(axis=1)
    clear = [i for i, ok in zip(ids, keep, strict=True) if ok]
    if len(clear) != count or clear[weights.argmax()] != ids[control]:
        raise ValueError("crystal control mismatch")
    rows = []
    for i, w in zip(clear, weights, strict=True):
        chain = [(fixed | poses[i])[a] for a in AXES]
        rows.append(
            dict(index=i, support=float(w), chi=[angle(*chain[j : j + 4]) for j in range(4)])
        )
    return dict(backbone=backbone, rows=rows, crystal=ids[control], eligible=len(ids))


def run(panel, out, python):
    out.mkdir()
    write(out / "rule.json", dict(rule=RULE, script=sha(Path(__file__).read_bytes())))
    subset = out / "subset"
    subset.mkdir()
    data, cases = {}, []
    for case in json.loads((panel / "plan.json").read_bytes()):
        (target,) = case["targets"]
        if target["res"] != "ARG" or case["depth"] != "after-CB":
            continue
        source = Path(case["input"]).read_bytes()
        digest, label = sha(source), case["label"]
        if (
            digest != case["source_sha"]
            or digest in data
            or Path(label).name != label
            or label in ("", "..")
        ):
            raise ValueError("invalid mask or label")
        rel = Path(label) / "shared-heavy/prepared.pdb"
        start = (panel / rel).read_bytes()
        (subset / rel).parent.mkdir(parents=True)
        (subset / rel).write_bytes(start)
        heavy = out / (label + ".pdb")
        heavy.write_bytes(
            b"".join(
                l
                for l in start.splitlines(True)
                if not (l.startswith((b"ATOM  ", b"HETATM")) and l[76:78].strip() in (b"H", b"D"))
            )
        )
        data[digest] = dict(candidates(source, target, heavy), start_sha=sha(start))
        cases.append(case)
    if not cases:
        raise ValueError("no ARG masks")
    write(out / "grid.json", data)
    subprocess.run(
        [python, __file__, "--query", str(out)], input=json.dumps(data), text=True, check=True
    )
    write(subset / "plan.json", cases)


if __name__ == "__main__":
    if sys.argv[1:2] == ["--query"]:
        query(json.load(sys.stdin), Path(sys.argv[2]))
    else:
        parser = argparse.ArgumentParser(description=__doc__)
        parser.add_argument("panel", type=Path)
        parser.add_argument("out", type=Path)
        parser.add_argument(
            "--python", type=Path, default=Path.home() / "micromamba/envs/pyrosetta/bin/python"
        )
        args = parser.parse_args()
        run(args.panel, args.out, args.python)
