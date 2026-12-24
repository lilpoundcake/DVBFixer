"""Prospective private policy for small, generated-only diffusion corrections."""
from __future__ import annotations

import math
from dataclasses import asdict, dataclass, replace

from dvbfixer.model.diffusion.contract import AtomIdentity

BACKBONE = frozenset({"N", "CA", "C", "O"})


@dataclass(frozen=True)
class CorrectionPolicy:
    revision: str = "private-free-gap-small-correction-v1"
    backbone_rms_per_residue_A: float = .25
    backbone_atom_max_A: float = .50
    ca_max_A: float = .30
    heavy_max_A: float = 1.0
    native_fixed_max_A: float = 1e-7
    backbone_k_kj_mol_nm2: float = 10000.
    sidechain_k_kj_mol_nm2: float = 1000.
    max_iterations: int = 1000
    restart_count: int = 0
    timeout_seconds: int = 180
    platform: str = "Reference"
    random_seed: int = 7


POLICY = CorrectionPolicy()
LOCAL_POLICY = replace(POLICY, revision="private-free-gap-local-force-v2")


def checked_policy(data):
    for policy in (POLICY, LOCAL_POLICY):
        if data == asdict(policy):
            return policy
    raise ValueError("undeclared small-correction policy; do not relax bounds after a failure")


def movement_report(initial, final):
    if not initial or set(initial) != set(final):
        raise ValueError("correction coordinate identity axis changed")
    groups = {}
    for atom, point in initial.items():
        if not isinstance(atom, AtomIdentity) or any(len(p) != 3 or not all(math.isfinite(v) for v in p) for p in (point, final[atom])):
            raise ValueError("invalid correction identity or nonfinite coordinates")
        identity = atom.chain, atom.residue_number, atom.insertion_code
        groups.setdefault(identity, {})[atom.atom_name] = math.dist(point, final[atom])
    rows = []
    for residue, distances in sorted(groups.items()):
        if not BACKBONE <= distances.keys():
            raise ValueError("whole-gap correction requires a complete generated backbone")
        rms = math.sqrt(sum(distances[n]**2 for n in BACKBONE)/4)
        maximum, backbone_max, ca = max(distances.values()), max(distances[n] for n in BACKBONE), distances["CA"]
        rows.append({"residue": list(residue), "backbone_rms_A": rms, "backbone_max_A": backbone_max,
             "ca_A": ca, "heavy_max_A": maximum,
             "within_limits": rms <= POLICY.backbone_rms_per_residue_A and backbone_max <= POLICY.backbone_atom_max_A
                 and ca <= POLICY.ca_max_A and maximum <= POLICY.heavy_max_A})
    return {"per_residue": rows, "within_limits": all(row["within_limits"] for row in rows),
            "maxima": {name: max(row[name] for row in rows) for name in ("backbone_rms_A", "backbone_max_A", "ca_A", "heavy_max_A")}}


def admission_decision(*, admission_failures, catastrophic_bonds, all_l, geometry_passed):
    """Scientific refusals precede any call into the heavy-atom minimizer."""
    if admission_failures:
        return "reject-admission"
    if catastrophic_bonds:
        return "reject-catastrophic-chemistry"
    if not all_l:
        return "reject-raw-chirality"
    return "raw-clean-no-correction" if geometry_passed else "eligible-small-correction"
