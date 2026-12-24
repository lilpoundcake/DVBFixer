"""Private source-bound 1NON junction energy and restraint-removal experiment."""
from __future__ import annotations

import argparse
import json
import math
import os
from pathlib import Path

import numpy as np
from scripts.audit_retained_full_context_controls import atoms
from scripts.hybrid_gap_reconstruction import key, launch_worker
from scripts.mac_reconstruction_comparison import digest, save
from scripts.one_non_junction_worker import FIRST, SECOND, checked_protocol
from scripts.one_non_local_research import assess, environment, movements
from scripts.retained_evidence import freeze_code, verify_bindings

from dvbfixer.model.diffusion.contract import DiffusionRequest
from dvbfixer.model.diffusion.runner_refinement import rewrite_generated_coordinates


def validate_states(root, case):
    request = DiffusionRequest.from_json((case / "request.json").read_text())
    source = atoms(case / "source.pdb")
    protocol = json.loads((root / "payload.json").read_text())
    parent = Path(protocol["parent"])
    original = json.loads((parent / "payload.json").read_text())
    allowed = set(map(tuple, original["observed_mobile"]))
    generated = set(map(key, request.generated_atoms))
    if {tuple(row["identity"]): row["xyz"] for row in original["source"]} != {a: list(row["xyz"]) for a, row in source.items()}:
        raise ValueError("parent source anchors are not the original observations")
    before = json.loads((root / "native-before.json").read_text())
    parent_before = json.loads((parent / "native-before.json").read_text())
    parent_after = json.loads((parent / "native-after.json").read_text())
    parent_points = parent_before["coordinates"] if protocol["mode"].startswith("matched-") else parent_after["coordinates"]
    if before["atoms"] != parent_before["atoms"] or before["coordinates"] != parent_points:
        raise ValueError("complete native resume does not reproduce independently")
    reports = []
    states = [("before", before["coordinates"])]
    for stage in range(1, checked_protocol(protocol)+1):
        states.append((f"pass-{stage}", json.loads((root / f"pass-{stage}.json").read_text())["coordinates"]))
    for label, points in states:
        if len(points) != len(before["atoms"]) or not np.isfinite(points).all():
            raise ValueError("incomplete or nonfinite native state")
        coords = {}
        for row, start, point in zip(before["atoms"], before["coordinates"], points, strict=True):
            identity = tuple(row["identity"])
            mobile = not row["virtual"] and (identity in allowed | generated or row["hydrogen"])
            if row["mobile"] != mobile or (not mobile and start != point):
                raise ValueError("native particle mobility/fixation changed")
            if identity in source or identity in generated:
                if identity in coords:
                    raise ValueError("duplicate native heavy identity")
                coords[identity] = point
        if set(coords) != set(source) | generated:
            raise ValueError("heavy-atom ownership changed")
        candidate = root / f"{label}.pdb"
        updates = {a: np.asarray(coords[key(a)]) for a in (*request.fixed_atoms, *request.generated_atoms) if key(a) in allowed | generated}
        with candidate.open("x") as stream:
            stream.write(rewrite_generated_coordinates((parent / "starting.pdb").read_text(), updates))
        readback = atoms(candidate)
        if set(readback) != set(coords) or any(readback[a]["xyz"] != tuple(float(f"{v:.3f}") for v in p) for a, p in coords.items()):
            raise ValueError("serialized coordinates differ from native return")
        if any(readback[a]["line"] != source[a]["line"] for a in source if a not in allowed):
            raise ValueError("fixed source records changed")
        report = assess(request, case / "source.pdb", candidate, allowed)
        motion, outside = movements(source, {a: {"xyz": p} for a, p in coords.items()}, allowed)
        within = outside <= 1e-7 and all(row["within_limits"] for row in motion)
        report.update(native_movement_bounds_passed=within, native_outside_mask_max_A=outside,
                      native_max_observed_movements_A={k: max(row[k] for row in motion) for k in ("backbone_rms_A", "CA_A", "heavy_max_A")},
                      native_junction_C_N_A=math.dist(coords[FIRST], coords[SECOND]),
                      serialized_junction_C_N_A=math.dist(readback[FIRST]["xyz"], readback[SECOND]["xyz"]))
        report["coordinate_policy_passed"] &= within
        report["validation_passed"] &= within
        report["quality_status"] = "accepted" if report["validation_passed"] else "rejected"
        save(root / f"{label}-result.json", report)
        reports.append({"state": label, **{k: report[k] for k in (
            "quality_status", "geometry_passed", "coordinate_policy_passed", "native_movement_bounds_passed",
            "native_outside_mask_max_A", "native_junction_C_N_A", "serialized_junction_C_N_A",
            "native_max_observed_movements_A", "full_geometry_error_counts", "warning_counts", "global_all_l", "candidate_sha256")}})
    final = json.loads((root / "native-after.json").read_text())
    if final["coordinates"] != states[-1][1]:
        raise ValueError("last retained state is not the optimizer return")
    return reports


def run(args):
    import dvbfixer

    code_root = Path(__file__).resolve().parents[1]
    if Path(dvbfixer.__file__).resolve().parent != code_root / "src/dvbfixer":
        raise ValueError("set PYTHONPATH to this worktree's src and root; do not validate with main")
    root, case = args.output.resolve(), args.case.resolve()
    root.mkdir(parents=True, exist_ok=False)
    request = DiffusionRequest.from_json((case / "request.json").read_text())
    if digest(case / "source.pdb") != request.normalized_pdb.sha256 or len(request.fixed_atoms) != 5040 or len(request.generated_atoms) != 556:
        raise ValueError("requires the original retained 1NON request")
    parents = {"energy-only": case / "polish-rfd3-local-1000-attempt01",
               "remove-junction": case / "junction-rfd3-local-1000-attempt01"}
    if args.matched:
        parents = {"matched-modeller": case / "local-retry/modeller-local", "matched-rfd3": case / "local-retry/rfd3-local"}
        payloads = [json.loads((parent / "payload.json").read_text()) for parent in parents.values()]
        if payloads[0] != payloads[1]:
            raise ValueError("matched backends do not share identical original payloads")
    files = [case / n for n in ("source.pdb", "request.json", "local-mask.json")]
    for mode, parent in parents.items():
        parent_plan = case / "local-retry/plan.json" if args.matched else parent / "plan.json"
        verify_bindings(json.loads(parent_plan.read_text())["source_code_and_input_sha256"], (parent_plan,))
        receipt_path = case / "independent-readback-v2.json" if args.matched else parent / "independent-readback.json"
        receipt = json.loads(receipt_path.read_text())
        expected_digest = receipt["cells"]["modeller-local" if mode == "matched-modeller" else "rfd3-local"]["candidate_sha256"] if args.matched else receipt["candidate_sha256"]
        if expected_digest != digest(parent / "candidate.pdb"):
            raise ValueError("retained parent candidate binding failed")
        files.extend(parent / n for n in ("payload.json", "starting.pdb", "native-before.json", "native-after.json",
                                         "native.json", "candidate.pdb", "result.json"))
        files.extend((parent_plan, receipt_path))
        arm = root / mode
        arm.mkdir()
        save(arm / "payload.json", {"mode": mode, "parent": str(parent), "passes": 6 if args.matched else 0 if mode == "energy-only" else 3,
             "iteration_cap": 3000, "tolerance": 1e-6, "fd_steps_A": [1e-4, 5e-5]})
        files.append(arm / "payload.json")
    files.extend(code_root / n for n in ("scripts/one_non_junction_followup.py", "scripts/one_non_junction_worker.py",
                 "scripts/local_gap_rosetta_worker.py", "scripts/one_non_local_research.py", "scripts/retained_evidence.py",
                 "scripts/hybrid_gap_reconstruction.py", "scripts/audit_anchor_calibration_grid.py",
                 "src/dvbfixer/model/diffusion/anchor_acceptance.py", "src/dvbfixer/model/diffusion/validate.py"))
    save(root / "plan.json", {"protocol": "private-1non-matched-junction-v1" if args.matched else "private-1non-junction-followup-v1", "case": str(case),
         "source_code_and_input_sha256": {str(p): digest(p) for p in files},
         "release_arm": "remove only B90:C-B91:N harmonic term; retain source anchors, trans restraints and all mobility",
         "release_calls": 3, "per_call_iteration_cap": 3000, "tolerance": 1e-6,
         "matched_protocol": "saved packed coordinates -> base500 -> base1000 -> harmonic-junction1000 -> remove-only-junction3x3000" if args.matched else None,
         "adaptive_case_limitation": "B90-B91 target was selected using earlier RFD3 results, not prospectively across new cases",
         "energy_audit": "not repeated in matched arms" if args.matched else "weighted terms and six endpoint-coordinate central differences at 1e-4 and 5e-5 A; objective-consistent CartesianMultifunc readback supersedes direct-set_xyz gradient vectors",
         "no_global_stationarity_claim": True, "new_sampling_calls": 0, "new_packing_calls": 0,
         "thresholds_unchanged": True, "timeout_per_arm_seconds": 1800,
         "resources": "existing CPU runtime, one thread, guarded RSS8GiB, no solvent", "public_capability": False})
    freeze_code(root / "plan.json")
    results = {}
    env = environment()
    env["PYTHONPATH"] = os.pathsep.join((str(code_root / "src"), str(code_root)))
    for mode in parents:
        arm = root / mode
        command = [str(args.python.absolute()), "-m", "scripts.one_non_junction_worker", str(arm)]
        save(arm / "command.json", command)
        execution = launch_worker(command, arm, env, 1800)
        verify_bindings(json.loads((root / "plan.json").read_text())["source_code_and_input_sha256"])
        if execution["returncode"] or execution["guard_stop_reason"] is not None:
            raise ValueError(f"{mode} failed; all failure evidence retained without retry")
        results[mode] = validate_states(arm, case)
    save(root / "summary.json", {"execution_status": "completed", "states": results,
         "native_stop_reason": "unavailable; successful MoverStatus is not convergence evidence",
         "scope": "one retained RFD3 proposal; no superiority or broad qualification claim",
         "plan_sha256": digest(root / "plan.json")})
    print(json.dumps(results))


def audit_retained(root):
    """Re-read frozen inputs and every native/serialized checkpoint; no optimizer."""
    import shutil

    plan = json.loads((root / "plan.json").read_text())
    verify_bindings(plan["source_code_and_input_sha256"], (root / "plan.json",))
    case = Path(plan["case"])
    summary = json.loads((root / "summary.json").read_text())
    output = root / "independent-readback-v2"
    output.mkdir(exist_ok=False)
    for mode, expected in summary["states"].items():
        original, replay = root / mode, output / mode
        replay.mkdir()
        payload = json.loads((original / "payload.json").read_text())
        names = ["payload.json", "native-before.json", "native-after.json"]
        names.extend(f"pass-{n}.json" for n in range(1, checked_protocol(payload)+1))
        for name in names:
            shutil.copyfile(original / name, replay / name)
        actual = validate_states(replay, case)
        if expected != actual:
            raise ValueError("retained geometry, movement or serialized custody does not reproduce")
        before = json.loads((original / "native-before.json").read_text())
        final = json.loads((original / "native-after.json").read_text())
        if payload["mode"] not in {"energy-only", "remove-junction"} or final["new_atom_pair_restraints"] != 0:
            raise ValueError("readback requires the unaugmented release control")
        parent_native = json.loads((Path(payload["parent"]) / "native.json").read_text())
        if before["parent_score"] != parent_native["score"] or not math.isclose(
                before["base_score"]+before["removed_penalty"], parent_native["score"], abs_tol=1e-6):
            raise ValueError("removal did not change the objective by exactly the recorded harmonic term")
        previous_score = before["base_score"]
        for stage in range(1, checked_protocol(payload)+1):
            state = json.loads((original / f"pass-{stage}.json").read_text())
            if state["score_before"] != previous_score or state.get("junction_restraint_active", False):
                raise ValueError("release-arm objective or score chain changed")
            previous_score = state["score_after"]
        native = json.loads((original / "native.json").read_text())
        if native["score"] != previous_score or final["base_score"] != previous_score:
            raise ValueError("final native score differs from retained optimizer return")
        final_points = {tuple(row["identity"]): point for row, point in zip(before["atoms"], final["coordinates"], strict=True)}
        if any(row["xyz"] != final_points[tuple(row["identity"])] for row in native["atoms"]):
            raise ValueError("final requested coordinates differ from native state")
    gradient_path = root / "objective-consistent-gradient-readback-v2.json"
    derivatives = json.loads(gradient_path.read_text())
    for row in derivatives:
        if not row["endpoint_analytic_numeric_agree_1e-3"] or row["new_minimizer_calls"] != 0:
            raise ValueError("objective-consistent endpoint derivative control failed")
        for sample in row["objective_consistent_finite_differences"]:
            terms = sample["symmetric_extension_dE_dd_REU_per_A"]
            if not math.isclose(sum(v for k,v in terms.items() if k != "total"), terms["total"], abs_tol=1e-5):
                raise ValueError("term directional derivatives do not sum to the objective derivative")
        if not math.isclose(sum(v for k,v in row["weighted_energy_REU"].items() if k != "total"), row["objective_REU"], abs_tol=1e-6):
            raise ValueError("weighted Cartesian energy components do not reproduce")
    proof = {"plan_sha256": digest(root / "plan.json"), "states_revalidated": sum(map(len, summary["states"].values())),
         "same_serialized_digests_and_scientific_decisions": True, "native_fixation_and_inventory_rechecked": True,
         "original_inputs_unchanged": True, "objective_consistent_gradient_readback_sha256": digest(gradient_path),
         "new_minimizer_calls": 0, "auditor_sha256": digest(Path(__file__)),
         "qualified_stability": "only three declared minimizer continuations; not dynamics or global stationarity"}
    verify_bindings(plan["source_code_and_input_sha256"], (root / "plan.json",))
    save(root / "independent-readback-v2.json", proof)
    return proof


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--python", type=Path, default=Path("/Users/lilpoundcake/micromamba/envs/pyrosetta/bin/python"))
    parser.add_argument("--matched", action="store_true", help="Equal-budget controls from each backend's saved packed state")
    parser.add_argument("--audit-only", action="store_true", help="Revalidate retained release control without optimization")
    args = parser.parse_args()
    if args.audit_only:
        print(json.dumps(audit_retained(args.output.resolve())))
    else:
        run(args)
