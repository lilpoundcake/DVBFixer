"""Private ff19SB/OBC2 comparison of already-built sidechain alternatives."""
import argparse
import csv
import json
import math
import shutil
from pathlib import Path

import numpy as np
from openmm import Context, LocalEnergyMinimizer, Platform, VerletIntegrator, unit
from openmm.app import CutoffNonPeriodic, ForceField, PDBFile

from dvbfixer.ffutils.dat import DatRecord
from scripts.chemical_reconstruction_geometry_comparison import key, topology
from scripts.probe_h_ranked_rotamers import baseline_readback
from scripts.probe_matched_coverage import evaluate
from scripts.probe_public_branch_panel import key as pdb_key
from scripts.probe_public_branch_panel import records, sha
from scripts.readback_matched_coverage import readback


def mobile_hydrogens(mask, elements, graph, owned):
    # A fixed boundary atom (CB for the after-CB masks) also needs its
    # generated H fitted to the changed direction of its heavy neighbor.
    parents = mask | {k for atom in mask for k in graph[atom] if elements[k] != "H"}
    return {k for k in owned if elements[k] == "H" and graph[k] & parents}


def rank(paths, source, target, *, reverse_background=False, relaxation="original", diagnostics=False):
    if (relaxation == "shell" or diagnostics) and target["res"] != "ARG":
        raise ValueError("guanidinium shell scoring and term diagnostics require an arginine target")
    rows = []
    accepted = []
    for path in paths:
        checks = baseline_readback(path, source, target)
        row = dict(candidate=path.parent.name, failed=[k for k, ok in checks.items() if not ok])
        rows.append(row)
        if not row["failed"]:
            accepted.append((path, row))
    if not accepted:
        return None, rows
    reference = accepted[-1 if reverse_background else 0][0]
    pdb = PDBFile(str(reference))
    original, elements, graph = topology(str(reference))
    residue_names = {pdb_key(l): l[17:20] for l in records(reference.read_bytes())}
    site = tuple(target["site"])
    mask = {(*site, n) for n in target["names"]}
    owned = DatRecord.load(reference.with_suffix(".dat")).added_keys()
    hydrogens = mobile_hydrogens(mask, elements, graph, owned)
    shell = set()
    if relaxation == "shell":
        from scripts.probe_arg_pose_terms import shell_hydrogens
        shell = shell_hydrogens(accepted, site, original, graph, elements, owned, topology)
    if not hydrogens:
        raise ValueError("no generated sidechain H to relax")
    keys = [key(a) for a in pdb.topology.atoms()]
    mobile = hydrogens | shell
    fixed = np.array([k not in mobile for k in keys])
    ff = ForceField("amber19/protein.ff19SB.xml", "amber19/tip3p.xml", "implicit/obc2.xml")
    system = ff.createSystem(pdb.topology, nonbondedMethod=CutoffNonPeriodic, nonbondedCutoff=1.6 * unit.nanometers,
                             constraints=None, rigidWater=False, removeCMMotion=False)
    for i in np.flatnonzero(fixed):
        system.setParticleMass(int(i), 0)
    if diagnostics:
        for i, force in enumerate(system.getForces()):
            force.setForceGroup(i)
    context = Context(system, VerletIntegrator(.001), Platform.getPlatformByName("CPU"), {"Threads": "1"})
    best = None
    for order, (path, row) in enumerate(accepted):
        coords, other_elements, other_graph = topology(str(path))
        if (other_graph != graph or other_elements != elements
                or {pdb_key(l): l[17:20] for l in records(path.read_bytes())} != residue_names
                or DatRecord.load(path.with_suffix(".dat")).added_keys() != owned
                or any(coords[k] != p for k, p in original.items() if elements[k] != "H" and k not in mask)):
            raise ValueError(f"{path}: incomparable chemistry or heavy environment")
        # Use the same surrounding H coordinates in every score, including waters.
        moving = mask | hydrogens
        start = np.array([coords[k] if k in moving else original[k] for k in keys])
        context.setPositions(start * unit.angstrom)
        tolerance = 10. if relaxation == "original" else 5. * math.sqrt(np.mean(~fixed))
        LocalEnergyMinimizer.minimize(context, tolerance=tolerance, maxIterations=100 if relaxation == "original" else 500)
        state = context.getState(getPositions=True, getEnergy=True, getForces=True)
        after = state.getPositions(asNumpy=True).value_in_unit(unit.angstrom)
        if not np.allclose(after[fixed], start[fixed], rtol=0, atol=1e-8):
            raise ValueError("score minimization moved a fixed atom")
        energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        if not math.isfinite(energy):
            raise ValueError("nonfinite OBC2 energy")
        forces = state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer)
        row.update(energy_kj_mol=energy, mobile_H=int(sum(~fixed)), shell_H=len(shell),
                   mobile_force_rms=float(np.sqrt(np.mean(forces[~fixed]**2))))
        if diagnostics:
            from scripts.probe_arg_pose_terms import head_terms
            row["direct_head_terms"] = head_terms(system, pdb, keys, graph, elements, site, after)
            row["system_terms"] = {f.getName(): context.getState(getEnergy=True, groups={i}).getPotentialEnergy()
                                   .value_in_unit(unit.kilojoule_per_mole) for i, f in enumerate(system.getForces())}
        if best is None or (energy, order) < best[:2]:
            best = energy, order, path
    return best[2], rows


def main(panel, alternatives, out, *, all_poses, reverse_background=False, relaxation="original", diagnostics=False):
    out.mkdir()
    cases = json.loads((panel / "plan.json").read_bytes())
    for case in cases:
        source = Path(case["input"]).read_bytes()
        if sha(source) != case["source_sha"]:
            raise ValueError("source changed")
        label = case["label"]
        if all_poses:
            paths = sorted((alternatives/label).glob("pose-*-run-1/prepared.pdb"),
                           key=lambda p: int(p.parent.name.split("-")[1]))
        else:
            paths = [p for p in (panel/label/"shared-heavy/prepared.pdb",
                                 alternatives/label/"post-h/prepared.pdb") if p.exists()]
        site = out/label
        dest = site/"solvated"
        dest.mkdir(parents=True)
        (site/"input.pdb").write_bytes(source)
        case["input"] = str(site/"input.pdb")
        best, rows = rank(paths, source, case["targets"][0], reverse_background=reverse_background,
                          relaxation=relaxation, diagnostics=diagnostics)
        (dest/"ranking.json").write_text(json.dumps(dict(selected=best.parent.name if best else None, rows=rows), indent=2))
        if best:
            for suffix in (".pdb", ".dat"):
                shutil.copyfile(best.with_suffix(suffix), dest/("prepared"+suffix))
        else:
            (dest/"run.log").write_text("no candidate passed independent readback\n")
    # No held-out parent is opened until all choices are frozen.
    results = []
    for case in cases:
        row = {k: str(v) for k, v in evaluate(case, "solvated").items()}
        readback(case, row)
        results.append(row)
    with (out/"verified.csv").open("x") as stream:
        writer = csv.DictWriter(stream, fieldnames=dict.fromkeys(k for r in results for k in r), lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("panel", "alternatives", "out"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--all-poses", action="store_true")
    parser.add_argument("--relaxation", choices=["original", "tight", "shell"], default="original")
    parser.add_argument("--diagnostics", action="store_true", help="Record ARG head/environment and whole-system energies.")
    parser.add_argument("--reverse-background", action="store_true",
                        help="Sensitivity control: use the last eligible candidate's surrounding H.")
    args = parser.parse_args()
    main(args.panel.resolve(), args.alternatives.resolve(), args.out.resolve(), all_poses=args.all_poses,
         reverse_background=args.reverse_background, relaxation=args.relaxation, diagnostics=args.diagnostics)
