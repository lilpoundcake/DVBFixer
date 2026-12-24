"""Prospective correction policy, per-residue bounds and exact observed custody."""
from dataclasses import asdict

import numpy as np
import pytest
from scripts.free_gap_correction_policy import (
    POLICY,
    admission_decision,
    checked_policy,
    movement_report,
)
from scripts.run_free_gap_correction import same_evidence, verify_source_records

from dvbfixer.model.diffusion.contract import AtomIdentity


def test_policy_cannot_be_relaxed_silently():
    data = asdict(POLICY)
    assert checked_policy(data) is POLICY
    for changes in ({"backbone_atom_max_A": 1.}, {"restart_count": 1}, {"max_iterations": 2000}, {"platform": "CPU"}):
        with pytest.raises(ValueError, match="undeclared"):
            checked_policy({**data, **changes})


def test_admission_refuses_bad_chemistry_before_acceptance_or_refinement():
    args = {"admission_failures": (), "catastrophic_bonds": (), "all_l": True, "geometry_passed": True}
    assert admission_decision(**args) == "raw-clean-no-correction"
    assert admission_decision(**{**args, "geometry_passed": False}) == "eligible-small-correction"
    assert admission_decision(**{**args, "catastrophic_bonds": ("CB-CG",)}) == "reject-catastrophic-chemistry"
    assert admission_decision(**{**args, "all_l": False}) == "reject-raw-chirality"
    assert admission_decision(**{**args, "admission_failures": ("source-changed",)}) == "reject-admission"


def positions():
    return {AtomIdentity(chain, "82", code, name): np.zeros(3) for chain,code in (("D", ""), ("d", "A"))
            for name in ("N", "CA", "C", "O", "CB")}


def test_one_bad_backbone_atom_cannot_hide_in_a_whole_complex_average():
    before = positions()
    after = {a: p.copy() for a,p in before.items()}
    after[AtomIdentity("d", "82", "A", "C")] += [.51, 0., 0.]
    report = movement_report(before, after)
    assert not report["within_limits"]
    assert report["per_residue"][0]["within_limits"]
    assert not report["per_residue"][1]["within_limits"]
    assert report["maxima"]["backbone_max_A"] == pytest.approx(.51)


def test_sidechain_and_ca_bounds_are_separate_from_backbone_rms():
    before = positions()
    for atom,delta in ((AtomIdentity("D", "82", "", "CB"), 1.01), (AtomIdentity("D", "82", "", "CA"), .31)):
        after = {a:p.copy() for a,p in before.items()}
        after[atom] += [delta, 0., 0.]
        assert not movement_report(before, after)["within_limits"]


def test_movements_refuse_incomplete_or_nonfinite_axes():
    before = positions()
    with pytest.raises(ValueError, match="identity axis"):
        movement_report(before, {})
    incomplete = {a:p for a,p in before.items() if a.atom_name != "O"}
    with pytest.raises(ValueError, match="complete"):
        movement_report(incomplete, incomplete)
    after = {a:p.copy() for a,p in before.items()}
    after[next(iter(after))][0] = np.nan
    with pytest.raises(ValueError, match="nonfinite"):
        movement_report(before, after)


def test_observed_record_copy_is_exact_not_merely_rounded_coordinate_equality():
    line = "ATOM      1  CA  ALA d  82A      1.000   2.000   3.000  1.00 10.00           C  \n"
    atom = AtomIdentity("d", "82", "A", "CA")
    verify_source_records(line, line+"END\n", (atom,))
    with pytest.raises(ValueError, match="observed source record"):
        verify_source_records(line, line.replace("1.000", "1.001"), (atom,))
    with pytest.raises(ValueError, match="observed source record"):
        verify_source_records(line, line.replace("10.00", "11.00"), (atom,))


def test_readback_normalizes_json_containers_without_loosening_numeric_bounds():
    assert same_evidence({"findings": (), "distance": .5}, {"findings": [], "distance": .5})
    assert not same_evidence({"distance": .5}, {"distance": .5+1e-12})
    with pytest.raises(ValueError):
        same_evidence({"distance": float("nan")}, {"distance": float("nan")})
