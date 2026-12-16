"""Input waters are selected before OpenMM places any hydrogens."""

from io import StringIO

import pytest

from dvbfixer.ffutils.water import select_input_waters

app = pytest.importorskip("openmm.app")


def _model(oxygen_x: float):
    pdb = app.PDBFile(StringIO(
        f"HETATM    1  O   HOH A 460    {oxygen_x:8.3f}   0.000   0.000  1.00  0.00           O\n"
        "HETATM    2  O5  3YB B   1       0.870   0.000   0.000  1.00  0.00           O\n"
        "HETATM    3  C1  3YB B   1       2.270   0.000   0.000  1.00  0.00           C\n"
        "HETATM    4 NA    NA C   1      20.000   0.000   0.000  1.00  0.00          NA\n"
        "CONECT    2    3\nEND\n"
    ))
    return app.Modeller(pdb.topology, pdb.positions)


def test_remove_displaced_water_without_removing_sugar_or_ion():
    model = _model(0)
    select_input_waters(model, False)
    assert [r.name for r in model.topology.residues()] == ["3YB", "NA"]
    assert {frozenset((a.name, b.name)) for a, b in model.topology.bonds()} == {frozenset(("O5", "C1"))}


def test_keep_water_reports_overlap_instead_of_silently_discarding_it():
    model = _model(0)
    with pytest.raises(ValueError, match=r"A/HOH460/O overlaps B/3YB1/O5 \(0.870 Å\)"):
        select_input_waters(model, True)
    assert model.topology.getNumAtoms() == 4
    clear = _model(-4)
    select_input_waters(clear, True)
    assert clear.topology.getNumAtoms() == 4
