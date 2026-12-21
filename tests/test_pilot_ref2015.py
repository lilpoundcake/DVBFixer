from types import SimpleNamespace

import pytest
from scripts.pilot_ref2015 import audit_import, choose


def test_spread_order_breaks_ties():
    assert choose([-4, -5, -5]) == 1
    assert choose([0]) == 0


@pytest.mark.parametrize("scores", [[], [0, None], [float("nan"), 1], [1, float("inf")]])
def test_no_partial_selection(scores):
    assert choose(scores) is None


def test_import_preserves_observed_identity_and_position():
    info = SimpleNamespace(chain=lambda i: "d", number=lambda i: 17, icode=lambda i: "A")
    residue = SimpleNamespace(
        nheavyatoms=lambda: 1,
        atom_type=lambda j: SimpleNamespace(is_virtual=lambda: False),
        atom_name=lambda j: " CA ",
        name3=lambda: "ARG",
        xyz=lambda j: SimpleNamespace(x=1, y=2, z=3),
    )
    pose = SimpleNamespace(pdb_info=lambda: info, size=lambda: 1, residue=lambda i: residue)
    key = ("d", "17", "A", "CA")
    atoms = {key: ("ARG", (1, 2, 3))}
    assert audit_import(pose, atoms)["max_shift"] == 0
    with pytest.raises(ValueError, match="delta"):
        audit_import(pose, {key: ("ARG", (1, 2, 3.001))})
    with pytest.raises(ValueError, match="lost"):
        audit_import(pose, {**atoms, ("D", "17", "", "CA"): atoms[key]})
