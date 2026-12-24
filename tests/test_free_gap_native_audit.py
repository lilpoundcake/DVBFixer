"""Native-axis custody and geometry alarms; no models, packing or minimization."""
import numpy as np
import pytest
from scripts.audit_free_gap_native import bond_measurements, decode_axis

from dvbfixer.model.diffusion.contract import AtomIdentity


def example():
    axis = (AtomIdentity("d", "82", "A", "CA"), AtomIdentity("d", "82", "A", "CB"),
            AtomIdentity("D", "82", "A", "CA"))
    metadata = {"src_component": np.array(["d82A", "d82A", "D82A"]),
                "gt_atom_name": np.array(["CA", "CB", "CA"]), "atom_name": np.array(["CA", "V0", "CA"]),
                "element": np.array(["C", "C", "C"]), "res_name": np.array(["ALA"]*3),
                "is_motif_atom_with_fixed_coord": np.array([False, False, True]),
                "is_motif_atom_with_fixed_seq": np.ones(3, dtype=bool)}
    return axis, metadata, dict.fromkeys(axis, "ALA"), {axis[2]}, set(axis[:2])


def test_chemical_names_use_gt_not_virtual_slot_and_preserve_chain_case_and_icode():
    axis, metadata, names, fixed, generated = example()
    assert decode_axis(metadata, names, fixed, generated) == axis


@pytest.mark.parametrize("field,values", [
    ("gt_atom_name", ["CA", "CA", "CA"]),
    ("src_component", ["d82A", "d82A", "X82A"]),
    ("element", ["C", "O", "C"]),
    ("is_motif_atom_with_fixed_coord", [True, False, True]),
    ("is_motif_atom_with_fixed_seq", [True, False, True]),
    ("res_name", ["ALA", "GLY", "ALA"]),
])
def test_inconsistent_native_ownership_sequence_or_identity_refuses(field, values):
    _, metadata, names, fixed, generated = example()
    metadata[field] = np.array(values)
    with pytest.raises(ValueError):
        decode_axis(metadata, names, fixed, generated)


def test_native_bond_collapse_preexists_rigid_fit_and_no_source_copy_can_fix_it():
    axis, _, _, _, generated = example()
    points = np.array([[0., 0., 0.], [.02, 0., 0.], [2., 0., 0.]])
    bonds = np.array([[0, 1, 1], [1, 2, 1]])
    original = points.copy()
    rows = bond_measurements(axis, points, bonds, generated)
    rotation = np.array([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]])
    moved = bond_measurements(axis, points@rotation+np.array([10., 20., 30.]), bonds, generated)
    assert rows[0]["distance_A"] == pytest.approx(.02)
    assert [r["distance_A"] for r in rows] == pytest.approx([r["distance_A"] for r in moved])
    np.testing.assert_array_equal(points, original)


def test_native_bonds_refuse_dangling_duplicate_or_nonfinite_state():
    axis, _, _, _, generated = example()
    points = np.zeros((3, 3))
    for bonds in (np.array([[0, 3, 1]]), np.array([[0, 1, 1], [1, 0, 1]]), np.array([[0, 0, 1]])):
        with pytest.raises(ValueError):
            bond_measurements(axis, points, bonds, generated)
    points[0, 0] = np.nan
    with pytest.raises(ValueError, match="nonfinite"):
        bond_measurements(axis, points, np.array([[0, 1, 1]]), generated)
