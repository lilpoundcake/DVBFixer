"""Private exact-state junction energy audit and declared restraint-removal control."""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

from scripts.local_gap_rosetta_worker import (
    build_native_state,
    checked_junction_restraint,
    resume_coordinates,
    save,
)

FIRST = ("B", "90", "", "C")
SECOND = ("B", "91", "", "N")


def checked_protocol(payload):
    matched = payload.get("mode") in {"matched-modeller", "matched-rfd3"}
    expected = {"mode": payload.get("mode"), "parent": payload.get("parent"),
                "passes": 6 if matched else 0 if payload.get("mode") == "energy-only" else 3,
                "iteration_cap": 3000, "tolerance": 1e-6, "fd_steps_A": [1e-4, 5e-5]}
    if payload != expected or payload["mode"] not in {"energy-only", "remove-junction", "matched-modeller", "matched-rfd3"} or not payload["parent"]:
        raise ValueError("undeclared junction follow-up protocol")
    return payload["passes"]


def directional_slope(gradient, first, second):
    """dE/dd for symmetric extension of a bond, with its centre fixed."""
    distance = math.dist(first, second)
    if distance < 1e-8:
        raise ValueError("degenerate junction direction")
    unit = [(b-a)/distance for a, b in zip(first, second, strict=True)]
    return sum((gradient[1][i]-gradient[0][i])*unit[i]/2 for i in range(3))


def energy_audit(pose, score, atom_ids, xyz, metadata):
    """Read-only weighted energies; derivatives require CartesianMultifunc readback."""
    from pyrosetta import rosetta as r

    terms = list(score.get_nonzero_weighted_scoretypes())
    names = [r.core.scoring.name_from_score_type(t) for t in terms]
    def values(active_pose):
        total = score(active_pose)
        weighted = {name: score.get_weight(t)*active_pose.energies().total_energies()[t]
                    for name, t in zip(names, terms, strict=True)}
        if not math.isclose(sum(weighted.values()), total, rel_tol=1e-10, abs_tol=1e-6):
            raise ValueError("weighted terms do not reproduce objective")
        return {"total": total, **weighted}
    original = [xyz(tuple(row["identity"])) for row in metadata]
    baseline = values(pose)
    if original != [xyz(tuple(row["identity"])) for row in metadata]:
        raise ValueError("read-only energy audit changed native coordinates")
    restored = values(pose)
    if any(not math.isclose(baseline[k], restored[k], abs_tol=1e-6, rel_tol=1e-10) for k in baseline):
        raise ValueError("energy audit did not restore the original objective")
    return {"junction_C_N_A": math.dist(xyz(FIRST), xyz(SECOND)), "weighted_energy_REU": baseline,
            "weights": {name: score.get_weight(t) for name, t in zip(names, terms, strict=True)},
            "derivative_policy": "use scripts.one_non_junction_gradient; single-atom set_xyz is not the optimizer's coordinate-update path",
            "all_coordinates_unchanged": True}


def main(root):
    import pyrosetta
    from pyrosetta import rosetta as r

    protocol = json.loads((root / "payload.json").read_text())
    passes = checked_protocol(protocol)
    matched = protocol["mode"].startswith("matched-")
    parent = Path(protocol["parent"])
    payload = json.loads((parent / "payload.json").read_text())
    restraint = checked_junction_restraint(payload)
    if bool(restraint) != (bool(passes) and not matched) or payload["policy"] != "local" or payload["seed"] != 101:
        raise ValueError("follow-up parent does not match the declared arm")
    pyrosetta.init('-mute all -constant_seed -jran 101 -multithreading:total_threads 1 -ex1 -ex2aro -ignore_unrecognized_res false')
    pose, score, source, generated, local, atom_ids, metadata, amides, xyz = build_native_state(payload, parent / "starting.pdb")
    if FIRST not in generated or SECOND not in local:
        raise ValueError("junction endpoints are not in the unchanged mobile mask")
    i, j = atom_ids[FIRST].rsd(), atom_ids[SECOND].rsd()
    if pose.residue(i).connected_residue_at_upper() != j or pose.residue(j).connected_residue_at_lower() != i:
        raise ValueError("junction polymer connection is missing")
    saved_before = json.loads((parent / "native-before.json").read_text())
    saved_after = json.loads((parent / "native-after.json").read_text())
    points = resume_coordinates(metadata, saved_before, saved_after, expected_parent_cap=500 if matched else 1000)
    if matched:
        points = saved_before["coordinates"]
    if len(points) != len(metadata) or any(len(p) != 3 or not all(math.isfinite(v) for v in p) for p in points):
        raise ValueError("incomplete or nonfinite packed/resumed native state")
    for row, point in zip(metadata, points, strict=True):
        pose.set_xyz(atom_ids[tuple(row["identity"])], r.numeric.xyzVector_double_t(*point))
    if points != [xyz(tuple(row["identity"])) for row in metadata]:
        raise ValueError("native resume changed coordinates")
    old = {"score": saved_before["score"]} if matched else json.loads((parent / "native.json").read_text())
    base = score(pose)
    if not math.isclose(base, old.get("base_score", old["score"]), rel_tol=1e-10, abs_tol=1e-6):
        raise ValueError("original base score did not resume")
    penalty = ((math.dist(xyz(FIRST), xyz(SECOND))-1.33)/.02)**2 if restraint else 0.
    if not math.isclose(base+penalty, old["score"], rel_tol=1e-10, abs_tol=1e-6):
        raise ValueError("removed energy is not exactly the parent harmonic penalty")
    if score.get_weight(r.core.scoring.atom_pair_constraint) != 0:
        raise ValueError("new objective still includes an atom-pair constraint")
    before = [xyz(tuple(row["identity"])) for row in metadata]
    save(root / "native-before.json", {"atoms": metadata, "coordinates": before, "base_score": base,
         "parent_score": old["score"], "removed_penalty": penalty, "trans_amides": amides,
         "all_parent_coordinates_exact": True, "original_source_anchors_retained": True,
         "packing_executed": False, "version": pyrosetta.version()})
    if not matched:
        save(root / "energy-before.json", energy_audit(pose, score, atom_ids, xyz, metadata))
    movemap = r.core.kinematics.MoveMap()
    movemap.set_bb(False)
    movemap.set_chi(False)
    movemap.set_jump(False)
    for row in metadata:
        movemap.set_atom(atom_ids[tuple(row["identity"])], row["mobile"])
    previous = before
    added_constraint = None
    for stage in range(1, passes+1):
        if matched and stage == 3:
            added_constraint = r.core.scoring.constraints.AtomPairConstraint(atom_ids[FIRST], atom_ids[SECOND],
                                  r.core.scoring.func.HarmonicFunc(1.33, .02))
            pose.add_constraint(added_constraint)
            score.set_weight(r.core.scoring.atom_pair_constraint, 1.)
        if matched and stage == 4:
            if not pose.remove_constraint(added_constraint):
                raise ValueError("matched control failed to remove exactly the added junction constraint")
            score.set_weight(r.core.scoring.atom_pair_constraint, 0.)
        cap = (500 if stage == 1 else 1000 if stage <= 3 else 3000) if matched else 3000
        initial = score(pose)
        mover = r.protocols.minimization_packing.MinMover(movemap, score, 'lbfgs_armijo_nonmonotone', 1e-6, True)
        mover.cartesian(True)
        mover.max_iter(cap)
        mover.apply(pose)
        current = [xyz(tuple(row["identity"])) for row in metadata]
        if any(a != b for row, a, b in zip(metadata, before, current, strict=True) if not row["mobile"]):
            raise ValueError("restraint-removal minimizer moved a fixed native particle")
        save(root / f"pass-{stage}.json", {"coordinates": current, "score_before": initial, "score_after": score(pose),
             "junction_C_N_A": math.dist(xyz(FIRST), xyz(SECOND)), "iteration_cap": cap,
             "junction_restraint_active": matched and stage == 3,
             "maximum_atom_step_A": max(math.dist(a, b) for a, b in zip(previous, current, strict=True)),
             "last_move_status": str(mover.get_last_move_status()), "reported_score_diff": mover.score_diff_after_minimization(),
             "actual_iterations": None, "native_stop_reason": "not exposed by installed MinMover binding",
             "native_convergence_proven": False, "LBFGS_history_reinitialized": True})
        previous = current
    if not matched:
        save(root / "energy-after.json", energy_audit(pose, score, atom_ids, xyz, metadata))
    save(root / "native-after.json", {"coordinates": previous, "base_score": score(pose),
         "junction_C_N_A": math.dist(xyz(FIRST), xyz(SECOND)), "minimizer_calls": passes,
         "new_packing_calls": 0, "new_sampling_calls": 0, "new_atom_pair_restraints": 0})
    save(root / "native.json", {"atoms": [{"identity": list(a), "xyz": xyz(a)} for a in [*source, *sorted(generated)]],
         "score": score(pose), "outside_mask_max_A": max(math.dist(p, xyz(a)) for a, p in source.items() if a not in local)})


if __name__ == "__main__":
    output = Path(sys.argv[1]).resolve()
    try:
        main(output)
    except Exception as exc:
        import traceback
        save(output / "native-failure.json", {"error": str(exc), "traceback": traceback.format_exc()})
        raise
