"""Private post-H rotamer trial; only generated atoms move, no reference in selection."""
import csv
import json
import math
import shutil
import sys
from pathlib import Path

import numpy as np
from openmm import Context, Platform, VerletIntegrator, unit
from openmm.app import ForceField, PDBFile
from scipy.spatial.transform import Rotation

from dvbfixer.diagnose.geometry import VDW_RADII_ANGSTROM
from dvbfixer.ffutils.dat import DatRecord
from scripts.chemical_reconstruction_geometry_comparison import audit, key, topology
from scripts.probe_long_rotamer_availability import rotation_pieces, torsion_grid
from scripts.probe_matched_coverage import evaluate
from scripts.probe_public_branch_panel import key as pdb_key
from scripts.probe_public_branch_panel import records, sha
from scripts.readback_matched_coverage import readback


def select(path, source, target, folder):
    pdb = PDBFile(str(path))
    atoms = list(pdb.topology.atoms())
    keys = [key(a) for a in atoms]
    idx = {k: i for i, k in enumerate(keys)}
    xyz, elements, graph = topology(str(path))
    start = np.array([xyz[k] for k in keys])
    lines = path.read_bytes().splitlines(True)
    indices = [i for i, l in enumerate(lines) if l.startswith((b"ATOM  ", b"HETATM"))]
    owned = DatRecord.load(path.with_suffix(".dat")).added_keys()
    observed = {pdb_key(l) for l in records(source)}
    file_keys = [pdb_key(lines[i]) for i in indices]
    if (len(idx) != len(atoms) or len(set(file_keys)) != len(atoms)
            or owned != set(file_keys) - observed
            or any(int(a.id) != int(lines[i][6:11]) for a, i in zip(atoms, indices, strict=True))):
        raise ValueError("ambiguous PDB transport or ownership")
    site = tuple(target["site"])
    mask = {(*site, n) for n in target["names"]}
    mobile = {k for i, k in enumerate(keys) if k[:3] == site and file_keys[i] in owned
              and (k in mask or elements[k] == "H")}
    if not mask <= mobile:
        raise ValueError("target includes an observation")
    pieces = [(idx[a], idx[b], sorted(idx[k] for k in moved))
              for a, b, moved in rotation_pieces(target, graph, mobile)]
    moving = sorted(set().union(*(set(ids) for _, _, ids in pieces)))
    # Within three covalent bonds use bonded geometry, not a clash threshold.
    # The CB is stationary. Triangle inequality bounds even an extended sidechain
    # by its covalent contour length; use all atoms rather than a case-specific box.
    pairs = []
    for i in moving:
        excluded = {keys[i]}
        for _ in range(3):
            excluded |= {n for k in excluded for n in graph[k]}
        pairs.extend((i, j) for j, k in enumerate(keys) if k not in excluded
                     and (j not in moving or j > i))
    left, right = np.array(pairs).T
    radii = np.array([VDW_RADII_ANGSTROM[elements[k]] for k in keys])
    cutoffs = (radii[left] + radii[right] - .9)**2
    ff = ForceField("amber19/protein.ff19SB.xml", "amber19/tip3p.xml")
    context = Context(ff.createSystem(pdb.topology), VerletIntegrator(.001),
                      Platform.getPlatformByName("CPU"), {"Threads": "1"})
    trials = []
    best = None
    best_pose = None
    for angles in torsion_grid(len(pieces), expand=True):
        coords = start.copy()
        for angle, (a, b, ids) in zip(angles, pieces, strict=True):
            if angle:
                axis = coords[b] - coords[a]
                rot = Rotation.from_rotvec(math.radians(angle) * axis / np.linalg.norm(axis))
                coords[ids] = coords[b] + rot.apply(coords[ids] - coords[b])
        coords[moving] = np.round(coords[moving], 3)
        delta = coords[left] - coords[right]
        clashes = int(np.count_nonzero(np.einsum("ij,ij->i", delta, delta) <= cutoffs))
        trial = dict(angles=angles, contacts=clashes)
        trials.append(trial)
        if clashes:
            continue
        points = {k[-1]: coords[idx[k]] for k in mask}
        fixed = {k: coords[i] for i, k in enumerate(keys) if k not in mask}
        trial["issues"] = audit(str(path), target["res"], target["res"], site, points, fixed_context=fixed)
        if trial["issues"]:
            continue
        context.setPositions(coords * unit.angstrom)
        energy = context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        if not math.isfinite(energy):
            raise ValueError("nonfinite candidate energy")
        trial["energy_kj_mol"] = energy
        if best is None or energy < best["energy_kj_mol"]:
            best, best_pose = trial, coords
    (folder / "selection.json").write_text(json.dumps(dict(trials=trials, best=best), indent=2))
    if best is None:
        (folder / "run.log").write_text("no candidate passes post-H contacts and heavy geometry\n")
        return
    for i in moving:
        n = indices[i]
        field = "".join(f"{v:8.3f}" for v in best_pose[i]).encode()
        lines[n] = lines[n][:30] + field + lines[n][54:]
    (folder / "prepared.pdb").write_bytes(b"".join(lines))
    shutil.copyfile(path.with_suffix(".dat"), folder / "prepared.dat")


def main(panel, out):
    out.mkdir()
    cases = json.loads((panel / "plan.json").read_bytes())
    for case in cases:
        source = Path(case["input"]).read_bytes()
        if sha(source) != case["source_sha"]:
            raise ValueError("damaged source digest mismatch")
        site = out / case["label"]
        folder = site / "post-h"
        folder.mkdir(parents=True)
        (site / "input.pdb").write_bytes(source)
        case["input"] = str(site / "input.pdb")
        path = panel / case["label"] / "shared-heavy/prepared.pdb"
        if not path.exists():
            (folder / "run.log").write_text("shared prepare did not publish\n")
        else:
            select(path, source, case["targets"][0], folder)
    # Reference is opened only after *every* selection has finished.
    rows = []
    for case in cases:
        row = {k: str(v) for k, v in evaluate(case, "post-h").items()}
        readback(case, row)
        rows.append(row)
    with (out / "verified.csv").open("x") as stream:
        writer = csv.DictWriter(stream, fieldnames=dict.fromkeys(k for row in rows for k in row))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
