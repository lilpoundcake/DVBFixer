import pytest
from scripts.probe_variant_ownership import declared_names

from dvbfixer.ffutils.dat import DatRecord


@pytest.mark.parametrize(
    "override,expected",
    [({"A:35:B": "GLH"}, True), ({"A:35:": "GLH"}, False), ({"a:35:B": "GLH"}, False), ({}, False)],
)
def test_variant_identity_is_exact(override, expected):
    pdb = b"ATOM      1  CD  GLH A  35B      0.100   0.000   0.000  1.00  0.00           C  \n"
    atom = dict(atom="CD", chain="A", resid="35", icode="B", element="C", resname="GLU")
    record = DatRecord(added_atoms=[atom], variant_overrides=override)
    assert declared_names(pdb, record)[1] is expected
    assert atom["resname"] == "GLU"
    atom["element"] = "Fe"
    assert not declared_names(pdb, record)[1]
