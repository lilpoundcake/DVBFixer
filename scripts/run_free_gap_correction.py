"""Private prospective small-correction pilot on saved diffusion proposals only."""
from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
from dataclasses import asdict
from io import StringIO
from pathlib import Path

import numpy as np
from scripts.audit_free_gap_native import save, sha
from scripts.audit_mac_reconstruction_smoke import inventory
from scripts.free_gap_correction_policy import POLICY, admission_decision, movement_report
from scripts.hybrid_gap_reconstruction import launch_worker
from scripts.one_non_local_research import assess
from scripts.retained_evidence import freeze_code, verify_bindings

from dvbfixer.model.diffusion.contract import AtomIdentity, DiffusionRequest
from dvbfixer.model.diffusion.runner_refinement import rewrite_generated_coordinates


def catastrophic_bonds(text, generated):
    """Canonical PDB template graph; never infer bonds from the bad distances."""
    from openmm.app import PDBFile
    from openmm.unit import angstrom

    pdb = PDBFile(StringIO(text))
    coordinates = np.asarray(pdb.positions.value_in_unit(angstrom))
    def identity(atom):
        return AtomIdentity(atom.residue.chain.id, str(atom.residue.id), atom.residue.insertionCode.strip(), atom.name)
    result = []
    for first, second in pdb.topology.bonds():
        a, b = identity(first), identity(second)
        if a not in generated and b not in generated:
            continue
        if first.element is None or second.element is None or first.element.symbol == "H" or second.element.symbol == "H":
            continue
        distance = float(np.linalg.norm(coordinates[first.index]-coordinates[second.index]))
        if distance < .9 or distance > 2.2:
            result.append({"first": asdict(a), "second": asdict(b), "distance_A": distance})
    return result


def verify_source_records(source, candidate, fixed):
    def records(text):
        result = {}
        for line in text.splitlines(keepends=True):
            if line.startswith(("ATOM  ", "HETATM")):
                atom = AtomIdentity(line[21], line[22:26].strip(), line[26].strip(), line[12:16].strip())
                if atom in result:
                    raise ValueError("duplicate candidate or source atom")
                result[atom] = line
        return result
    a, b = records(source), records(candidate)
    if set(a) != set(fixed) or any(a[atom] != b.get(atom) for atom in fixed):
        raise ValueError("an observed source record changed")


def same_evidence(first, second):
    """Dataclass tuples and stored JSON lists are equivalent; numbers are not rounded."""
    return json.loads(json.dumps(first, allow_nan=False)) == json.loads(json.dumps(second, allow_nan=False))


def evaluate_return(work):
    request = DiffusionRequest.from_json((work / "request.json").read_text())
    original = inventory(work / "input.pdb")
    returned = json.loads((work / "returned-coordinates.json").read_text())
    final = {AtomIdentity(**row["atom"]): np.asarray(row["xyz_A"], dtype=float) for row in returned}
    if len(final) != len(returned) or set(final) != set(request.generated_atoms):
        raise ValueError("returned native generated identity axis changed")
    initial = {a: original[a][2] for a in request.generated_atoms}
    native_motion = movement_report(initial, final)
    native = json.loads((work / "native-result.json").read_text())
    if native_motion != native["native_movement"]:
        raise ValueError("native movement does not reproduce independently")
    text = rewrite_generated_coordinates((work / "input.pdb").read_text(), final)
    verify_source_records((work / "source.pdb").read_text(), text, request.fixed_atoms)
    with (work / "postprocess.pdb").open("x") as stream:
        stream.write(text)
    serialized = inventory(work / "postprocess.pdb")
    if set(serialized) != set(original) or any(serialized[a][:2] != original[a][:2] for a in original):
        raise ValueError("postprocess inventory or chemistry changed")
    serial_motion = movement_report(initial, {a: serialized[a][2] for a in request.generated_atoms})
    after = assess(request, work / "source.pdb", work / "postprocess.pdb")
    fixed_pass = native["native_fixed_max_A"] <= POLICY.native_fixed_max_A
    passed = bool(after["validation_passed"] and native_motion["within_limits"] and serial_motion["within_limits"] and fixed_pass)
    result = {"execution_status": "completed", "quality_status": "accepted" if passed else "rejected",
         "validation_passed": passed, "full_geometry": after, "native_movement": native_motion,
         "serialized_movement": serial_motion, "native_fixed_max_A": native["native_fixed_max_A"],
         "observed_source_records_byte_identical": True, "postprocess_sha256": sha(work / "postprocess.pdb"),
         "new_structural_minimizer_calls": 1, "new_sampling_calls": 0, "scientific_qualification": False}
    if passed:
        shutil.copyfile(work / "postprocess.pdb", work / "candidate.pdb")
    save(work / "result.json", result)
    return result


def run(args):
    import dvbfixer

    code_root = Path(__file__).resolve().parents[1]
    if Path(dvbfixer.__file__).resolve().parent != code_root / "src/dvbfixer":
        raise ValueError("use this worktree's source, not the main checkout")
    project, audited, output = args.project.resolve(), args.audit.resolve(), args.output.resolve()
    parent_plan = audited / "plan.json"
    verify_bindings(json.loads(parent_plan.read_text())["source_code_and_input_sha256"], (parent_plan,))
    parent_summary = json.loads((audited / "summary.json").read_text())
    expected_labels = {f"1UBQ-{s}" for s in (7, 42, 101, 102, 103, 104)} | {f"1NON-{s}" for s in (101, 102, 103)}
    if set(parent_summary["results"]) != expected_labels:
        raise ValueError("pilot must retain the exact nine previously audited proposals")
    output.mkdir(parents=True, exist_ok=False)
    bindings = {str(audited / n): sha(audited / n) for n in ("plan.json", "summary.json")}
    for name in ("scripts/run_free_gap_correction.py", "scripts/free_gap_openmm_worker.py", "scripts/free_gap_correction_policy.py",
                 "scripts/one_non_local_research.py", "scripts/audit_free_gap_native.py", "scripts/hybrid_gap_reconstruction.py",
                 "src/dvbfixer/model/diffusion/boundary_refinement.py", "src/dvbfixer/ffutils/geometry.py"):
        path = code_root / name
        bindings[str(path)] = sha(path)
    for label in sorted(expected_labels):
        if label.startswith("1NON"):
            request_path = project / "tmp/1non-backends/attempt01/context-request.json"
            source = project / "tmp/1non-backends/attempt01/protein-only.pdb"
        else:
            parent = project / f"tmp/mac-reconstruction-2026-11-11/rfd3-explicit-seed{label.split('-')[1]}/audit"
            request_path, source = parent / "evaluation-mask.json", parent / "source.pdb"
        candidate = audited / label / "source-restored.pdb"
        if sha(candidate) != parent_summary["results"][label]["stages"]["source-restored"]["sha256"]:
            raise ValueError("pilot candidate differs from the audited raw materialization")
        work = output / label
        work.mkdir()
        for initial, name in ((request_path, "request.json"), (source, "source.pdb"), (candidate, "input.pdb")):
            bindings[str(initial)] = sha(initial)
            shutil.copyfile(initial, work / name)
            bindings[str(work / name)] = sha(work / name)
    save(output / "plan.json", {"protocol": POLICY.revision, "policy": asdict(POLICY),
         "source_code_and_input_sha256": bindings, "labels": sorted(expected_labels),
         "max_new_structural_minimizer_calls": 2, "new_sampling_calls": 0,
         "admission_catastrophic_bond_interval_A": [.9, 2.2],
         "source_observations": "fixed massless heavy atoms; original observed PDB records unchanged",
         "restraints": "generated-only uniform backbone/sidechain positional restraints referenced to raw proposal; no targeted junction term",
         "preconditioning": False, "restarts": 0, "hidden_reference_supplied": False,
         "resources": "pressure-v2/RSS8GiB/CPU1thread; 180 seconds per child; no solvent",
         "public_capability": False, "retrospective_development_cases_not_prospective_accuracy_benchmark": True})
    freeze_code(output / "plan.json")
    admissions, results = {}, {}
    for label in sorted(expected_labels):
        work = output / label
        request = DiffusionRequest.from_json((work / "request.json").read_text())
        if sha(work / "source.pdb") != request.normalized_pdb.sha256:
            raise ValueError("pilot source binding failed")
        verify_source_records((work / "source.pdb").read_text(), (work / "input.pdb").read_text(), request.fixed_atoms)
        before = assess(request, work / "source.pdb", work / "input.pdb")
        broken = catastrophic_bonds((work / "input.pdb").read_text(), set(request.generated_atoms))
        decision = admission_decision(admission_failures=before["request_geometry"]["admission_failures"],
             catastrophic_bonds=broken, all_l=before["global_all_l"], geometry_passed=before["validation_passed"])
        admissions[label] = {"decision": decision, "catastrophic_bonds": broken, "raw_quality_status": before["quality_status"]}
        save(work / "admission.json", admissions[label])
        if decision != "eligible-small-correction":
            accepted = decision == "raw-clean-no-correction"
            if accepted:
                shutil.copyfile(work / "input.pdb", work / "candidate.pdb")
            results[label] = {"quality_status": "accepted-raw" if accepted else "rejected-before-minimization",
                              "admission": decision, "new_structural_minimizer_calls": 0, "new_sampling_calls": 0}
            save(work / "result.json", results[label])
    eligible = [label for label, row in admissions.items() if row["decision"] == "eligible-small-correction"]
    save(output / "admission-summary.json", admissions)
    if len(eligible) > 2:
        raise ValueError("more candidates than the predeclared two-call budget; no ranking or silent selection")
    env = {**os.environ, "PYTHONPATH": os.pathsep.join((str(code_root / "src"), str(code_root))),
           "PYTHONNOUSERSITE": "1", "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}
    for label in eligible:
        work = output / label
        inputs = {str(work / n): sha(work / n) for n in ("input.pdb", "source.pdb", "request.json", "admission.json")}
        save(work / "payload.json", {"policy": asdict(POLICY), "input_sha256": inputs, "admission_decision": admissions[label]["decision"]})
        command = [str(args.python.absolute()), "-m", "scripts.free_gap_openmm_worker", str(work)]
        save(work / "command.json", command)
        execution = launch_worker(command, work, env, POLICY.timeout_seconds)
        if execution["returncode"] or execution["guard_stop_reason"] is not None:
            results[label] = {"quality_status": "technical-failure", "execution": execution,
                 "new_structural_minimizer_attempts": 1, "retry_executed": False}
            save(work / "result.json", results[label])
        else:
            results[label] = evaluate_return(work)
        verify_bindings(bindings)
    if any(n == "pyrosetta" or n.startswith("pyrosetta.") or n == "modeller" or n.startswith("modeller.") for n in sys.modules):
        raise ValueError("pilot orchestrator loaded a forbidden reconstruction engine")
    save(output / "summary.json", {"policy": asdict(POLICY), "admissions": admissions, "results": results,
         "new_structural_minimizer_attempts": len(eligible), "new_sampling_calls": 0,
         "no_observed_atom_release": True, "thresholds_or_force_constants_changed_after_results": False,
         "public_capability": False, "scientific_qualification": False})
    print(json.dumps({label: row["quality_status"] for label, row in results.items()}))


def audit_retained(output):
    """Replay data custody, decisions, geometry and both motion checks, not optimization."""
    plan_path = output / "plan.json"
    plan = json.loads(plan_path.read_text())
    verify_bindings(plan["source_code_and_input_sha256"], (plan_path,))
    from scripts.free_gap_correction_policy import checked_policy

    checked_policy(plan["policy"])
    summary = json.loads((output / "summary.json").read_text())
    audit_root = output / "independent-readback-v2"
    audit_root.mkdir(exist_ok=False)
    outcomes = {}
    for label, expected in summary["results"].items():
        work = output / label
        replay = audit_root / label
        replay.mkdir()
        for name in ("source.pdb", "request.json", "input.pdb"):
            shutil.copyfile(work / name, replay / name)
        request = DiffusionRequest.from_json((work / "request.json").read_text())
        verify_source_records((work / "source.pdb").read_text(), (work / "input.pdb").read_text(), request.fixed_atoms)
        broken = catastrophic_bonds((work / "input.pdb").read_text(), set(request.generated_atoms))
        if broken != summary["admissions"][label]["catastrophic_bonds"]:
            raise ValueError("raw chemical admission findings do not reproduce")
        raw = assess(request, replay / "source.pdb", replay / "input.pdb")
        decision = admission_decision(admission_failures=raw["request_geometry"]["admission_failures"],
             catastrophic_bonds=broken, all_l=raw["global_all_l"], geometry_passed=raw["validation_passed"])
        if decision != summary["admissions"][label]["decision"]:
            raise ValueError("independent admission or skip decision changed")
        if expected["quality_status"] == "accepted-raw":
            if sha(work / "candidate.pdb") != sha(work / "input.pdb") or (work / "execution.json").exists():
                raise ValueError("clean raw proposal was rebuilt or optimized")
            outcomes[label] = "raw-byte-identical-no-minimization"
        elif expected["quality_status"] == "rejected-before-minimization":
            if not broken or (work / "candidate.pdb").exists() or (work / "execution.json").exists():
                raise ValueError("catastrophic input was optimized or published")
            outcomes[label] = "chemical-refusal-no-minimization"
        elif expected["quality_status"] in {"accepted", "rejected"}:
            for name in ("returned-coordinates.json", "native-result.json"):
                shutil.copyfile(work / name, replay / name)
            actual = evaluate_return(replay)
            if not same_evidence(actual, expected):
                raise ValueError("bounded correction status, coordinates or scientific gate does not reproduce")
            payload = json.loads((work / "payload.json").read_text())
            checked_policy(payload["policy"])
            if any(sha(Path(name)) != digest for name,digest in payload["input_sha256"].items()):
                raise ValueError("worker inputs changed")
            outcomes[label] = "native-and-serialized-motion-geometry-and-source-custody-reproduced"
        else:
            outcomes[label] = "technical-failure-retained-not-a-scientific-pass"
    proof = {"plan_sha256": sha(plan_path), "outcomes": outcomes, "new_structural_minimizer_calls": 0,
         "new_sampling_calls": 0, "auditor_sha256": sha(Path(__file__)), "thresholds_unchanged": True}
    verify_bindings(plan["source_code_and_input_sha256"], (plan_path,))
    save(output / "independent-readback-v2.json", proof)
    return proof


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, required=True)
    parser.add_argument("--audit", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--python", type=Path, default=Path(sys.executable))
    parser.add_argument("--audit-only", action="store_true")
    args = parser.parse_args()
    if args.audit_only:
        print(json.dumps(audit_retained(args.output.resolve())))
    else:
        run(args)
