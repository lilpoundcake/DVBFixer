"""Private post-H rotamer trial; only generated atoms move, no reference in selection."""
import argparse
import csv
import json
import math
import shutil
import tempfile
from pathlib import Path

import numpy as np
from openmm import Context, Platform, VerletIntegrator, unit
from openmm.app import ForceField, PDBFile
from scipy.spatial.transform import Rotation

from dvbfixer.diagnose.geometry import VDW_RADII_ANGSTROM
from dvbfixer.ffutils.dat import DatRecord
from dvbfixer.ffutils.geometry import find_d_residues
from scripts.chemical_reconstruction_geometry_comparison import audit, authority, key, topology
from scripts.probe_long_rotamer_availability import rotation_pieces, torsion_grid
from scripts.probe_matched_coverage import LONG, evaluate
from scripts.probe_public_branch_panel import key as pdb_key
from scripts.probe_public_branch_panel import records, sha
from scripts.probe_public_branch_panel import xyz as pdb_xyz
from scripts.readback_matched_coverage import readback


def baseline_readback(path, source, target, *, expected_state=None):
    """Reference-free admission for a single internal long sidechain after CB."""
    site = tuple(target["site"])
    mask = {(*site, n) for n in target["names"]}
    name = target["res"]
    expected_state = name if expected_state is None else expected_state
    if expected_state != name and (name, expected_state) != ("GLU", "GLH"):
        raise ValueError("unqualified target variant")
    coords, elements, graph = topology(str(path))
    inp = {pdb_key(l): pdb_xyz(l) for l in records(source)}
    out = {pdb_key(l): pdb_xyz(l) for l in records(path.read_bytes())}
    old_heavy = {pdb_key(l) for l in records(source) if l[76:78].strip() not in (b"H", b"D")}
    new_heavy = {pdb_key(l) for l in records(path.read_bytes()) if l[76:78].strip() not in (b"H", b"D")}
    state = authority(name, expected_state, *site).state.graph
    heavy = {a.name for a in state.atoms if a.element not in {"H", "D"}}
    expected = {frozenset(((*site, b.atom1), (*site, b.atom2))) for b in state.bonds
                if {b.atom1, b.atom2} <= heavy and {b.atom1, b.atom2}.intersection(target["names"])}
    actual = {frozenset((k, v)) for k in mask for v in graph[k] if elements[v] not in {"H", "D"}}
    pdb = PDBFile(str(path))
    system = ForceField("amber19/protein.ff19SB.xml", "amber19/tip3p.xml").createSystem(pdb.topology)
    record = DatRecord.load(path.with_suffix(".dat"))
    owned = record.added_keys()
    expected_h = {a.name for a in state.atoms if a.element == "H"}
    actual_h = {k[-1] for k, element in elements.items() if k[:3] == site and element == "H"}
    resnames = {l[17:20].decode().strip() for l in records(path.read_bytes()) if pdb_key(l)[:3] == site}
    return dict(observed=all(out.get(k) == v for k, v in inp.items()),
                 state=resnames == {expected_state} and actual_h == expected_h
                 and (record.variant_overrides or {}).get(":".join(site), name) == expected_state
                 and (expected_state != "GLH" or graph.get((*site, "HE2")) == {(*site, "OE2")}),
                composition=new_heavy == old_heavy | mask, ownership=owned == out.keys()-inp.keys() and mask <= owned,
                bonds=actual == expected, chirality=not find_d_residues(pdb.topology, pdb.positions),
                system=system.getNumParticles() == pdb.topology.getNumAtoms(),
                 geometry=not audit(str(path), name, expected_state, site, {k[-1]: coords[k] for k in mask}))


def select(path, source, target, folder, *, fallback=False, retain_eligible=False, angle_grid=None):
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

    def save_pose(dest, coords):
        rendered = lines.copy()
        for i in moving:
            n = indices[i]
            field = "".join(f"{v:8.3f}" for v in coords[i]).encode()
            rendered[n] = lines[n][:30] + field + lines[n][54:]
        (dest / "prepared.pdb").write_bytes(b"".join(rendered))
        shutil.copyfile(path.with_suffix(".dat"), dest / "prepared.dat")

    if angle_grid is None:
        angle_grid = torsion_grid(len(pieces), expand=True)
    for angles in angle_grid:
        coords = start.copy()
        for angle, (a, b, ids) in zip(angles, pieces, strict=True):
            if angle:
                axis = coords[b] - coords[a]
                rot = Rotation.from_rotvec(math.radians(angle) * axis / np.linalg.norm(axis))
                coords[ids] = coords[b] + rot.apply(coords[ids] - coords[b])
        coords[moving] = np.round(coords[moving], 3)
        delta = coords[left] - coords[right]
        squared = np.einsum("ij,ij->i", delta, delta)
        collisions = squared <= cutoffs
        clashes = int(np.count_nonzero(collisions))
        trial = dict(angles=angles, contacts=clashes)
        if not any(angles):
            trial["pairs"] = [dict(left=keys[left[k]], right=keys[right[k]],
                                   distance=math.sqrt(squared[k]), cutoff=math.sqrt(cutoffs[k]))
                              for k in np.flatnonzero(collisions)]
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
        if retain_eligible:
            dest = folder / f"pose-{len(trials)-1}-run-1"
            dest.mkdir()
            save_pose(dest, coords)
        if best is None or energy < best["energy_kj_mol"]:
            best, best_pose = trial, coords
    report = dict(trials=trials, best=best)
    if fallback and best is None:
        report["baseline_readback"] = baseline_readback(path, source, target)
    (folder / "selection.json").write_text(json.dumps(report, indent=2))
    if best is None:
        if fallback and all(report["baseline_readback"].values()):
            shutil.copyfile(path, folder / "prepared.pdb")
            shutil.copyfile(path.with_suffix(".dat"), folder / "prepared.dat")
            return
        (folder / "run.log").write_text("no candidate passes post-H contacts and heavy geometry\n")
        return
    save_pose(folder, best_pose)


def rescue(path, source, target, folder):
    """Keep accepted files verbatim; only isolated sidechain geometry can trigger selection."""
    report = {"decision": "refused"}
    try:
        if target["res"] not in LONG or set(target["names"]) != set(LONG[target["res"]][-1].split()):
            raise ValueError("not a supported after-CB mask")
        initial = baseline_readback(path, source, target)
        report["initial"] = initial
        failures = {name for name, ok in initial.items() if not ok}
        if not failures:
            for suffix in (".pdb", ".dat"):
                shutil.copyfile(path.with_suffix(suffix), folder / ("prepared" + suffix))
            report["decision"] = "unchanged"
        elif failures == {"geometry"}:
            with tempfile.TemporaryDirectory(dir=folder) as tmp:
                work = Path(tmp)
                select(path, source, target, work)
                (work / "selection.json").rename(folder / "selection.json")
                candidate = work / "prepared.pdb"
                if not candidate.exists():
                    raise ValueError("no passing rotamer")
                final = baseline_readback(candidate, source, target)
                report["final"] = final
                if not all(final.values()):
                    raise ValueError("candidate failed independent readback")
                candidate.rename(folder / candidate.name)
                candidate.with_suffix(".dat").rename(folder / "prepared.dat")
            report["decision"] = "rescued"
        else:
            raise ValueError("baseline failed: " + ", ".join(sorted(failures)))
    except (ValueError, KeyError) as exc:
        (folder / "run.log").write_text(f"geometry rescue refused: {exc}\n")
    (folder / "decision.json").write_text(json.dumps(report, indent=2))


def main(panel, out, *, fallback=False, geometry_only=False):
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
        elif geometry_only:
            if len(case["targets"]) != 1:
                raise ValueError("geometry-only panel requires one target per mask")
            rescue(path, source, case["targets"][0], folder)
        else:
            select(path, source, case["targets"][0], folder, fallback=fallback)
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
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=Path)
    parser.add_argument("out", type=Path)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--fallback", action="store_true", help="Retain an independently checked original if no candidate passes.")
    modes.add_argument("--geometry-only", action="store_true", help="Search only when the original fails local geometry alone.")
    args = parser.parse_args()
    main(args.panel.resolve(), args.out.resolve(), fallback=args.fallback, geometry_only=args.geometry_only)
