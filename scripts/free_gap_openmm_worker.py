"""One private bounded OpenMM correction; no observed mobility, model sampling or packing."""
from __future__ import annotations

import json
import sys
import traceback
from dataclasses import asdict
from pathlib import Path

import numpy as np
from scripts.audit_free_gap_native import save, sha
from scripts.audit_mac_reconstruction_smoke import inventory
from scripts.free_gap_correction_policy import BACKBONE, LOCAL_POLICY, checked_policy, movement_report

from dvbfixer.model.diffusion.contract import DiffusionRequest
from dvbfixer.profile_readiness import pdbfixer_resources_ready


def main(root):
    payload = json.loads((root / "payload.json").read_text())
    policy = checked_policy(payload["policy"])
    for name, expected in payload["input_sha256"].items():
        if sha(Path(name)) != expected:
            raise ValueError("worker input changed after declaration")
    if payload["admission_decision"] != "eligible-small-correction":
        raise ValueError("minimizer called on a skipped or refused proposal")
    if not pdbfixer_resources_ready():
        raise ValueError("PDBFixer resources unavailable; no fallback or repair of the user's environment")
    from dvbfixer.model.diffusion.anchor_policy import AnchorPositionRestraint
    from dvbfixer.model.diffusion.boundary_refinement import LocalForceNotConverged, refine_generated_region

    request = DiffusionRequest.from_json((root / "request.json").read_text())
    text = (root / "input.pdb").read_text()
    actual = inventory(root / "input.pdb")
    initial = {a: actual[a][2] for a in request.generated_atoms}
    restraints = tuple(AnchorPositionRestraint(a, tuple(float(x) for x in initial[a]),
                     policy.backbone_k_kj_mol_nm2 if a.atom_name in BACKBONE else policy.sidechain_k_kj_mol_nm2)
                       for a in request.generated_atoms)
    try:
        result = refine_generated_region(
            text, generated_residues=tuple(r for gap in request.gaps for r in gap.generated_residues),
            generated_atoms=request.generated_atoms, max_iterations=policy.max_iterations, restart_count=0,
            platform_name=policy.platform, random_seed=policy.random_seed, mobile_position_restraints=restraints,
            require_local_convergence=policy is LOCAL_POLICY)
    except LocalForceNotConverged as exc:
        save(root / "force-rejection.json", {"policy": policy.revision, "checks": exc.checks})
        return
    final = result.coordinates_angstrom
    motion = movement_report(initial, final)
    save(root / "returned-coordinates.json", [{"atom": asdict(a), "xyz_A": np.asarray(final[a]).tolist()} for a in request.generated_atoms])
    if result.fixed_heavy_displacement_angstrom_max is None:
        raise ValueError("native fixed-atom movement was not measured")
    report = {"native_movement": motion, "native_fixed_max_A": result.fixed_heavy_displacement_angstrom_max,
         "initial_energy_kj_mol": result.initial_energy_kj_mol, "final_energy_kj_mol": result.final_energy_kj_mol,
         "temporary_added_heavy_atoms_not_exported": [asdict(a) for a in result.temporary_added_heavy_atoms],
         "chirality_repairs": [asdict(r) for r in result.chirality_repairs], "platform": result.platform,
         "structural_minimizer_iteration_cap": policy.max_iterations, "actual_iterations": None,
         "convergence_claimed": policy is LOCAL_POLICY, "structural_restarts": 0, "source_atoms_mobile": False,
         "preparatory_operations": "temporary terminal completion and disposable H placement; no whole-gap reconstruction",
         "search_diagnostics": result.search_diagnostics}
    save(root / "native-result.json", report)
    if result.fixed_heavy_displacement_angstrom_max > policy.native_fixed_max_A:
        raise ValueError("native fixed atoms exceeded numerical fixation tolerance")
    if result.chirality_repairs:
        raise ValueError("small correction cannot silently reflect a residue")
    if any(a.atom_name != "OXT" for a in result.temporary_added_heavy_atoms):
        raise ValueError("temporary force-field topology required more than terminal OXT completion")
    if any(n == "pyrosetta" or n.startswith("pyrosetta.") or n == "modeller" or n.startswith("modeller.") for n in sys.modules):
        raise ValueError("free correction loaded a forbidden reconstruction engine")


if __name__ == "__main__":
    output = Path(sys.argv[1]).resolve()
    try:
        main(output)
    except Exception as exc:
        save(output / "failure.json", {"type": type(exc).__name__, "message": str(exc), "traceback": traceback.format_exc()})
        raise
