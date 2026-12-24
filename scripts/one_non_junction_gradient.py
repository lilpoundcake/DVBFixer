"""Read-only analytic Cartesian gradient cross-check; no minimization calls."""
from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path

from scripts.local_gap_rosetta_worker import build_native_state, save
from scripts.one_non_junction_worker import FIRST, SECOND, directional_slope


def main(root):
    import pyrosetta
    from pyrosetta import rosetta as r

    pyrosetta.init('-mute all -constant_seed -jran 101 -multithreading:total_threads 1 -ex1 -ex2aro -ignore_unrecognized_res false')
    rows = []
    for arm, state in (("energy-only", "before"), ("remove-junction", "before"), ("remove-junction", "after")):
        directory = root / arm
        protocol = json.loads((directory / "payload.json").read_text())
        parent = Path(protocol["parent"])
        payload = json.loads((parent / "payload.json").read_text())
        pose, score, _, _, _, atom_ids, metadata, _, xyz = build_native_state(payload, parent / "starting.pdb")
        points = json.loads((directory / f"native-{state}.json").read_text())["coordinates"]
        for row, point in zip(metadata, points, strict=True):
            pose.set_xyz(atom_ids[tuple(row["identity"])], r.numeric.xyzVector_double_t(*point))
        before = [xyz(tuple(row["identity"])) for row in metadata]
        objective = score(pose)
        move = r.core.kinematics.MoveMap()
        move.set_bb(False)
        move.set_chi(False)
        move.set_jump(False)
        for row in metadata:
            move.set_atom(atom_ids[tuple(row["identity"])], row["mobile"])
        mapping = r.core.optimization.CartesianMinimizerMap()
        mapping.setup(pose, move)
        score.setup_for_minimizing(pose, mapping)
        r.core.optimization.activate_dof_deriv_terms_for_cart_min(pose, score, mapping)
        variables = r.utility.vector1_double(mapping.ndofs())
        gradient = r.utility.vector1_double(mapping.ndofs())
        mapping.copy_dofs_from_pose(pose, variables)
        func = r.core.optimization.CartesianMultifunc(pose, mapping, score, False, False)
        rebuilt_objective = func(variables)
        func.dfunc(variables, gradient)
        endpoints = []
        indices = []
        for atom in (FIRST, SECOND):
            index = mapping.get_atom_index(atom_ids[atom])
            actual = mapping.get_atom(index) if index else None
            if not index or (actual.rsd(), actual.atomno()) != (atom_ids[atom].rsd(), atom_ids[atom].atomno()):
                raise ValueError(f"endpoint {atom} is not an analytic Cartesian variable: index={index}, ndofs={mapping.ndofs()}")
            endpoints.append([gradient[3*(index-1)+component] for component in (1, 2, 3)])
            indices.append(index)
        terms = list(score.get_nonzero_weighted_scoretypes())
        names = [r.core.scoring.name_from_score_type(t) for t in terms]
        def term_values(func=func, variables=variables, score=score, pose=pose, names=names, terms=terms):
            total = func(variables)
            values = {name: score.get_weight(t)*pose.energies().total_energies()[t]
                      for name, t in zip(names, terms, strict=True)}
            if not math.isclose(sum(values.values()), total, rel_tol=1e-10, abs_tol=1e-6):
                raise ValueError("Cartesian weighted terms do not sum to the objective")
            return {"total": total, **values}
        weighted = term_values()
        derivatives = []
        for step in (1e-4, 5e-5):
            by_term = {name: [[0.]*3 for _ in range(2)] for name in weighted}
            for endpoint, index in enumerate(indices):
                for component in (1, 2, 3):
                    dof = 3*(index-1)+component
                    centre = variables[dof]
                    variables[dof] = centre+step
                    plus = term_values()
                    variables[dof] = centre-step
                    minus = term_values()
                    variables[dof] = centre
                    for name in weighted:
                        by_term[name][endpoint][component-1] = (plus[name]-minus[name])/(2*step)
            func(variables)
            derivatives.append({"step_A": step, "endpoint_gradients_REU_per_A": by_term,
                  "symmetric_extension_dE_dd_REU_per_A": {
                      name: directional_slope(g, xyz(FIRST), xyz(SECOND)) for name,g in by_term.items()}})
        func(variables)
        historical = json.loads((directory / f"energy-{state}.json").read_text()).get("finite_differences")
        disagreement = None
        if historical:
            numerical = historical[-1]["endpoint_gradients_REU_per_A"]["total"]
            disagreement = max(abs(a-b) for x, y in zip(endpoints, numerical, strict=True) for a, b in zip(x, y, strict=True))
        agreed_error = max(abs(a-b) for x,y in zip(endpoints,derivatives[-1]["endpoint_gradients_REU_per_A"]["total"],strict=True)
                           for a,b in zip(x,y,strict=True))
        if before != [xyz(tuple(row["identity"])) for row in metadata]:
            raise ValueError("gradient evaluation changed coordinates")
        if not math.isclose(objective, rebuilt_objective, rel_tol=1e-10, abs_tol=1e-6):
            raise ValueError("Cartesian objective differs from the scored native state")
        if agreed_error > 1e-3:
            raise ValueError("analytic and objective-consistent numerical endpoint derivatives disagree")
        largest = max(range(1, len(gradient)+1), key=lambda n: abs(gradient[n]))
        atom = mapping.get_atom((largest-1)//3+1)
        identity = next(a for a, aid in atom_ids.items() if (aid.rsd(), aid.atomno()) == (atom.rsd(), atom.atomno()))
        rows.append({"arm": arm, "state": state, "objective_REU": objective, "dofs": mapping.ndofs(),
             "auditor_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
             "mobile_gradient_max_abs_REU_per_A": max(abs(v) for v in gradient),
             "mobile_gradient_RMS_REU_per_A": math.sqrt(sum(v*v for v in gradient)/len(gradient)),
             "endpoint_analytic_gradients_REU_per_A": endpoints, "endpoint_numeric_max_disagreement_REU_per_A": disagreement,
             "superseded_probe": "single-atom Pose.set_xyz finite differences do not reproduce the CartesianMultifunc coordinate-update path; do not use their endpoint vector norms",
             "objective_consistent_finite_differences": derivatives, "weighted_energy_REU": weighted,
             "largest_gradient_atom": identity, "largest_gradient_component": "xyz"[(largest-1)%3],
             "analytic_multifunc_numeric_max_disagreement_REU_per_A": agreed_error,
             "endpoint_analytic_numeric_agree_1e-3": True,
             "symmetric_extension_dE_dd_REU_per_A": directional_slope(endpoints, xyz(FIRST), xyz(SECOND)),
             "coordinates_unchanged": True, "new_minimizer_calls": 0})
    save(root / "objective-consistent-gradient-readback-v2.json", rows)
    print(json.dumps([{k:v for k,v in row.items() if k not in {"objective_consistent_finite_differences", "weighted_energy_REU"}} for row in rows]))


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
