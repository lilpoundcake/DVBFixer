"""Read-only native/export/source-restoration audit; no sampling or reconstruction engines."""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from collections import Counter
from dataclasses import asdict
from pathlib import Path

import numpy as np
from scripts.audit_mac_reconstruction_smoke import inventory
from scripts.mac_reconstruction_comparison import target_axis
from scripts.retained_evidence import freeze_code

from dvbfixer.model.diffusion.contract import AtomIdentity, DiffusionRequest
from dvbfixer.model.diffusion.geometry import weighted_kabsch
from dvbfixer.model.diffusion.pdb_materialize import materialize_candidate_pdb
from dvbfixer.model.diffusion.protein_atoms import _CANONICAL_ONE_TO_THREE
from dvbfixer.model.diffusion.staged_runtime import assessment_adapter
from dvbfixer.model.diffusion.validate import ValidationThresholds


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def save(path, value):
    with path.open("x") as stream:
        json.dump(value, stream, indent=2, ensure_ascii=False, allow_nan=False)
        stream.write("\n")


def decode_axis(metadata, expected_names, fixed, generated):
    """gt_atom_name is chemical identity; V0/V1/... are model representation slots."""
    axis, seen = [], set()
    labels = {}
    for atom in expected_names:
        label = f"{atom.chain}{atom.residue_number}{atom.insertion_code}"
        residue = atom.chain, atom.residue_number, atom.insertion_code
        if label in labels and labels[label] != residue:
            raise ValueError("ambiguous source-component identity")
        labels[label] = residue
    count = len(metadata["src_component"])
    for name in ("gt_atom_name", "res_name", "element", "is_motif_atom_with_fixed_coord", "is_motif_atom_with_fixed_seq"):
        if metadata[name].shape != (count,):
            raise ValueError("incomplete native atom axis")
    for i, label in enumerate(metadata["src_component"]):
        if str(label) not in labels:
            raise ValueError("native source component is not in the request")
        atom = AtomIdentity(*labels[str(label)], str(metadata["gt_atom_name"][i]))
        if atom in seen or atom not in expected_names or str(metadata["res_name"][i]) != expected_names[atom]:
            raise ValueError("duplicate or mismatched native chemical identity")
        if str(metadata["element"][i]).upper() != atom.atom_name[0]:
            raise ValueError("native chemical element mismatch")
        if bool(metadata["is_motif_atom_with_fixed_coord"][i]) != (atom in fixed):
            raise ValueError("native fixed-coordinate mask differs from original ownership")
        if not bool(metadata["is_motif_atom_with_fixed_seq"][i]):
            raise ValueError("native sequence is not fixed")
        axis.append(atom)
        seen.add(atom)
    if set(axis)-fixed != generated:
        raise ValueError("native generated atom inventory differs from request")
    return tuple(axis)


def bond_measurements(axis, points, bonds, generated):
    if points.shape != (len(axis), 3) or not np.isfinite(points).all():
        raise ValueError("nonfinite or incomplete native coordinates")
    if bonds.ndim != 2 or bonds.shape[1] != 3:
        raise ValueError("invalid native covalent graph")
    seen, rows = set(), []
    for i, j, _ in bonds:
        i, j = int(i), int(j)
        if min(i, j) < 0 or max(i, j) >= len(axis) or i == j:
            raise ValueError("invalid native bond endpoint")
        pair = tuple(sorted((i, j)))
        if pair in seen:
            raise ValueError("duplicate native covalent bond")
        seen.add(pair)
        if axis[i] in generated or axis[j] in generated:
            rows.append({"first": asdict(axis[i]), "second": asdict(axis[j]),
                         "distance_A": float(np.linalg.norm(points[i]-points[j]))})
    return rows


def request_names(request):
    axis = target_axis(request)
    residues = {(r.chain, r.residue_number, r.insertion_code): _CANONICAL_ONE_TO_THREE[letter]
                for target in request.target_sequences for r, letter in zip(axis[target.chain], target.sequence, strict=True)}
    return {a: residues[a.chain, a.residue_number, a.insertion_code] for a in (*request.fixed_atoms, *request.generated_atoms)}


def evaluate(request, source_path, native, directory):
    """One observed-only whole-assembly fit; restoration is an explicitly separate stage."""
    source = inventory(source_path)
    fixed = tuple(a for a in request.fixed_atoms if a in native)
    absent = set(request.fixed_atoms)-set(fixed)
    residue_axis = target_axis(request)
    terminals = {(rs[-1].chain, rs[-1].residue_number, rs[-1].insertion_code) for rs in residue_axis.values()}
    if any(a.atom_name != "OXT" or (a.chain, a.residue_number, a.insertion_code) not in terminals for a in absent):
        raise ValueError("unrepresented source atoms are not explicitly supported terminal OXT")
    if set(native) != set(fixed) | set(request.generated_atoms):
        raise ValueError("native output atom inventory differs from ownership")
    expected = request_names(request)
    if any(native[a][0] != expected[a] for a in native):
        raise ValueError("native output residue sequence differs from request")
    transform = weighted_kabsch(np.array([native[a][2] for a in fixed]), np.array([source[a][2] for a in fixed]))
    aligned = {a: transform.apply(np.asarray([v[2]]))[0] for a, v in native.items()}
    drift = np.array([np.linalg.norm(aligned[a]-source[a][2]) for a in fixed])
    all_axis = tuple((*request.fixed_atoms, *request.generated_atoms))
    names = tuple(expected[a] for a in all_axis)
    source_text = source_path.read_text()
    stages = {}
    boundaries = []
    for gap in request.gaps:
        if gap.left_anchor is not None:
            boundaries.append((gap.left_anchor, gap.generated_residues[0]))
        if gap.right_anchor is not None:
            boundaries.append((gap.generated_residues[-1], gap.right_anchor))
    limits = ValidationThresholds()
    for label in ("aligned-native", "source-restored"):
        points = [source[a][2] if a in absent or (label == "source-restored" and a in source) else aligned[a] for a in all_axis]
        text = materialize_candidate_pdb(source_text, all_axis, np.array(points), names, request)
        with (directory / f"{label}.pdb").open("x") as stream:
            stream.write(text)
        assessment = assessment_adapter(request, source_text)(text)
        by_atom = dict(zip(all_axis, points, strict=True))
        junctions = []
        for left, right in boundaries:
            carbon = AtomIdentity(left.chain, left.residue_number, left.insertion_code, "C")
            nitrogen = AtomIdentity(right.chain, right.residue_number, right.insertion_code, "N")
            distance = float(np.linalg.norm(by_atom[carbon]-by_atom[nitrogen]))
            junctions.append({"left": asdict(left), "right": asdict(right), "distance_A": distance,
                              "within_existing_limits": limits.junction_cn_angstrom_min <= distance <= limits.junction_cn_angstrom_max})
        stages[label] = {**asdict(assessment), "geometry_passed": assessment.geometry_passed,
                         "actionable_categories": dict(Counter(i.category for i in assessment.issues if i.actionable)),
                         "junctions_before_PDB_rounding": junctions,
                         "physical_failed_junctions": sum(not row["within_existing_limits"] for row in junctions),
                         "sha256": sha(directory / f"{label}.pdb")}
    represented = len(fixed)
    return {"represented_fixed_atoms": represented, "generated_atoms": len(request.generated_atoms),
            "source_only_atoms_not_neural": [asdict(a) for a in sorted(absent)],
            "native_fixed_after_single_observed_only_fit_A": {"rms": float(np.sqrt(np.mean(drift**2))), "max": float(drift.max())},
            "stages": stages, "native_observations_not_copied_before_drift_measurement": True,
            "native_stage_note": "one rigid fit; absent terminal OXT remains explicitly source-only; PDB precision applies",
            "rotation": transform.rotation.tolist(), "translation": transform.translation.tolist()}


def audit_large(case, run, output):
    request = DiffusionRequest.from_json((case / "context-request.json").read_text())
    source_path = case / request.normalized_pdb.path
    if sha(source_path) != request.normalized_pdb.sha256:
        raise ValueError("source bytes differ from request")
    with np.load(run / "transport/native-example.npz", allow_pickle=False) as data:
        metadata = {k: data[k].copy() for k in data.files}
    expected = request_names(request)
    axis = decode_axis(metadata, expected, set(request.fixed_atoms), set(request.generated_atoms))
    with np.load(run / "transport/native-transport.npz", allow_pickle=False) as data:
        native = data["final_X_L"].copy()
        fixed = data["is_motif_atom_with_fixed_coord"].copy()
        sequence = data["is_motif_atom_with_fixed_seq"].copy()
        token_map = data["atom_to_token_map"].copy()
    with np.load(run / "transport/native-forward-input.npz", allow_pickle=False) as forward:
        for key, value in (("is_motif_atom_with_fixed_coord", fixed), ("is_motif_atom_with_fixed_seq", sequence), ("atom_to_token_map", token_map)):
            if not np.array_equal(value, forward[key]):
                raise ValueError("recorded model-consumer feature differs from pre-forward feature")
    if (native.shape != (1, len(axis), 3) or not sequence.all()
            or not np.array_equal(fixed, metadata["is_motif_atom_with_fixed_coord"])):
        raise ValueError("final native arrays do not match the source-bound axis")
    points = native[0].astype(float)
    rows = bond_measurements(axis, points, metadata["bonds"], set(request.generated_atoms))
    decoded = {a: (expected[a], str(metadata["element"][i]), points[i]) for i, a in enumerate(axis)}
    receipt = evaluate(request, source_path, decoded, output)
    exports = list((run / "predictions").glob("*.cif.gz"))
    if len(exports) != 1:
        raise ValueError("missing or ambiguous native exporter output")
    exported = inventory(exports[0])
    if set(exported) != set(axis) or any(exported[a][:2] != decoded[a][:2] for a in axis):
        raise ValueError("native exporter altered atomic identity")
    ids = [a for a in request.fixed_atoms if a in exported]
    fit = weighted_kabsch(np.array([exported[a][2] for a in ids]), np.array([decoded[a][2] for a in ids]))
    export_error = np.linalg.norm(fit.apply(np.array([exported[a][2] for a in axis]))-points, axis=1)
    export_bonds = bond_measurements(axis, np.array([exported[a][2] for a in axis]), metadata["bonds"], set(request.generated_atoms))
    differences = [abs(a["distance_A"]-b["distance_A"]) for a, b in zip(rows, export_bonds, strict=True)]
    native_short = [i for i, row in enumerate(rows) if row["distance_A"] < .9]
    exported_short = [i for i, row in enumerate(export_bonds) if row["distance_A"] < .9]
    if float(export_error.max()) > .002 or max(differences) > .002 or native_short != exported_short:
        raise ValueError("native exporter changed more than the declared 0.002 A fidelity bound or altered collapse identity")
    receipt.update(native_bonds_touching_generated=len(rows), native_catastrophically_short_bonds=[r for r in rows if r["distance_A"] < .9],
                   native_short_backbone_bonds=sum(r["distance_A"] < .9 and r["first"]["atom_name"] in {"N", "CA", "C", "O"}
                       and r["second"]["atom_name"] in {"N", "CA", "C", "O"} for r in rows),
                   native_shortest_bond_A=min(r["distance_A"] for r in rows),
                   exporter_after_observed_fit_max_A=float(export_error.max()),
                   exporter_vs_native_max_bond_length_difference_A=max(differences),
                   same_short_bond_pairs_in_native_and_export=True,
                   shared_geometry_reports_short_bond_category=any("bond-length" in k or "bond_length" in k for k in receipt["stages"]["source-restored"]["actionable_categories"]),
                   native_bond_graph_has_all_712_peptides=peptide_graph_complete(axis, metadata["bonds"], request),
                   collapse_precedes_export_or_source_restoration=any(r["distance_A"] < .9 for r in rows),
                   final_consumer_masks_verified=True, native_sequence_and_chemical_names_verified=True,
                   all_input_features_or_sampler_correctness_proven=False)
    save(output / "native-generated-bonds.json", rows)
    save(output / "receipt.json", receipt)
    return receipt


def peptide_graph_complete(axis, bonds, request):
    present = {frozenset((axis[int(i)], axis[int(j)])) for i, j, _ in bonds}
    for residues in target_axis(request).values():
        for a, b in zip(residues, residues[1:]):
            carbon = AtomIdentity(a.chain, a.residue_number, a.insertion_code, "C")
            nitrogen = AtomIdentity(b.chain, b.residue_number, b.insertion_code, "N")
            if frozenset((carbon, nitrogen)) not in present:
                return False
    return True


def audit_saved_openmm_repairs(small, output, native_results):
    """Read historical generated-only OpenMM derivatives; never run a refiner."""
    root = small / "rfd3-explicit-generated-only-repair"
    policy = json.loads((root / "declaration.json").read_text())
    if (policy["max_iterations"] != 1000 or policy["restart_count"] != 0 or policy["observed_motion"]
            or policy["hidden_reference_to_refiner"] or not policy["raw_clean_cases_not_rebuilt"]):
        raise ValueError("historical OpenMM policy differs from recorded generated-only route")
    results = {}
    if sorted(policy["sampling_seeds"]) != [7, 42, 101, 102, 103, 104]:
        raise ValueError("historical OpenMM cohort differs from the six audited native cases")
    for seed in policy["sampling_seeds"]:
        if seed not in (7, 42, 101, 102, 103, 104):
            raise ValueError("historical OpenMM cohort differs from the six audited native cases")
        native_dir = small / f"rfd3-explicit-seed{seed}/audit"
        request = DiffusionRequest.from_json((native_dir / "evaluation-mask.json").read_text())
        raw = inventory(native_dir / "source-restored.pdb")
        if native_results[f"1UBQ-{seed}"]["stages"]["source-restored"]["geometry_passed"]:
            results[str(seed)] = {"status": "raw-clean-no-repair", "new_refinement_calls": 0}
            continue
        candidate = root / f"seed-{seed}/refined.pdb"
        final = inventory(candidate)
        if set(final) != set(raw) or any(final[a][:2] != raw[a][:2] for a in raw):
            raise ValueError("historical repair changed identity/inventory")
        if any(not np.array_equal(final[a][2], raw[a][2]) for a in request.fixed_atoms):
            raise ValueError("historical repair moved an observed atom")
        steps = {a: float(np.linalg.norm(final[a][2]-raw[a][2])) for a in request.generated_atoms}
        backbone = [v for a,v in steps.items() if a.atom_name in {"N", "CA", "C", "O"}]
        assessment = assessment_adapter(request, (native_dir / "source.pdb").read_text())(candidate.read_text())
        results[str(seed)] = {"status": "historical-OpenMM-derivative-rechecked", "geometry_passed": assessment.geometry_passed,
             "generated_heavy_rms_A": float(np.sqrt(np.mean([v*v for v in steps.values()]))),
             "generated_heavy_max_A": max(steps.values()), "generated_backbone_rms_A": float(np.sqrt(np.mean(np.square(backbone)))),
             "generated_backbone_max_A": max(backbone), "observed_coordinate_max_A": 0., "new_refinement_calls": 0,
             "candidate_sha256": sha(candidate), "assessment": asdict(assessment),
             "not_a_prospectively_bounded_small_correction_claim": True}
    save(output / "historical-openmm-repair-readback.json", {"policy": policy, "results": results})
    return results


def run(args):
    import dvbfixer

    code_root = Path(__file__).resolve().parents[1]
    if Path(dvbfixer.__file__).resolve().parent != code_root / "src/dvbfixer":
        raise ValueError("read-only audit must use this worktree's source, not another installed checkout")
    project, output = args.project.resolve(), args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    large = project / "tmp/1non-backends/attempt01"
    small = project / "tmp/mac-reconstruction-2026-11-11"
    runs = {"1NON-101": large / "rfd3-mps-sparse-rows-8g",
            "1NON-102": large / "prospective-102-103/102", "1NON-103": large / "prospective-102-103/103"}
    files = [large / "context-request.json", large / "protein-only.pdb", Path(__file__).resolve()]
    files.extend(code_root / name for name in (
        "scripts/audit_mac_reconstruction_smoke.py", "scripts/mac_reconstruction_comparison.py", "scripts/retained_evidence.py",
        "src/dvbfixer/model/diffusion/pdb_materialize.py", "src/dvbfixer/model/diffusion/staged_runtime.py",
        "src/dvbfixer/model/diffusion/anchor_acceptance.py", "src/dvbfixer/model/diffusion/validate.py"))
    for root in runs.values():
        files.extend(root / f"transport/{n}" for n in ("native-example.npz", "native-transport.npz", "native-forward-input.npz"))
        files.extend(sorted((root / "predictions").glob("*.cif.gz")))
    seeds = (7, 42, 101, 102, 103, 104)
    for seed in seeds:
        root = small / f"rfd3-explicit-seed{seed}"
        files.extend(root / f"audit/{n}" for n in ("evaluation-mask.json", "source.pdb", "source-restored.pdb", "audit.json"))
        files.extend(sorted((root / "predictions").glob("*.cif.gz")))
    repair = small / "rfd3-explicit-generated-only-repair"
    files.extend((repair / "declaration.json", repair / "seed-7/refined.pdb", repair / "seed-101/refined.pdb"))
    bindings = {str(p): sha(p) for p in files}
    save(output / "plan.json", {"protocol": "read-only-free-gap-native-audit-v1", "source_code_and_input_sha256": bindings,
         "cases": list(runs) + [f"1UBQ-{s}" for s in seeds], "new_sampling_or_refinement_calls": 0,
         "no_rosetta_or_modeller": True, "short_bond_alarm_A": .9, "shared_geometry_thresholds_unchanged": True,
         "native_export_fidelity_bound_A": .002, "fidelity_bound_is_not_a_geometry_acceptance_threshold": True,
         "scope": "retrospective two-case diagnostic; no held-out coordinates consumed or cohort qualification"})
    freeze_code(output / "plan.json")
    results = {}
    for label, root in runs.items():
        directory = output / label
        directory.mkdir()
        results[label] = audit_large(large, root, directory)
    for seed in seeds:
        root = small / f"rfd3-explicit-seed{seed}"
        directory = output / f"1UBQ-{seed}"
        directory.mkdir()
        request = DiffusionRequest.from_json((root / "audit/evaluation-mask.json").read_text())
        source = root / "audit/source.pdb"
        if sha(source) != request.normalized_pdb.sha256:
            raise ValueError("small-control source binding failed")
        predictions = list((root / "predictions").glob("*.cif.gz"))
        if len(predictions) != 1:
            raise ValueError("small-control native export is missing or ambiguous")
        results[f"1UBQ-{seed}"] = evaluate(request, source, inventory(predictions[0]), directory)
        save(directory / "receipt.json", results[f"1UBQ-{seed}"])
    repaired = audit_saved_openmm_repairs(small, output, results)
    if any(name == "pyrosetta" or name.startswith("pyrosetta.") or name == "modeller" or name.startswith("modeller.") for name in sys.modules):
        raise ValueError("read-only audit imported a forbidden reconstruction engine")
    if any(sha(Path(p)) != expected for p, expected in bindings.items()):
        raise ValueError("read-only input/code binding changed")
    save(output / "summary.json", {"results": results, "historical_openmm_repair_readback": repaired, "new_sampling_calls": 0, "new_refinement_calls": 0,
         "forbidden_engine_modules_imported": False, "bindings_unchanged": True,
         "scientific_qualification": False, "all_conditioning_features_validated": False})
    print(json.dumps({label: {"source_restored_geometry_passed": row["stages"]["source-restored"]["geometry_passed"],
          "native_short_bonds": len(row["native_catastrophically_short_bonds"]) if "native_catastrophically_short_bonds" in row else None,
          "native_fixed_max_A": row["native_fixed_after_single_observed_only_fit_A"]["max"]} for label, row in results.items()}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    run(parser.parse_args())
