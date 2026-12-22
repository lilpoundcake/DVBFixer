from pathlib import Path

import pytest
from scripts import ccd_native as native

SOURCE = Path(__file__).parent / "fixtures/protein_context/independent_followup/1CTF.pdb"


def test_native_water_excluded_and_no_arg_within_cutoff():
    data = SOURCE.read_bytes()
    row = {}
    with pytest.raises(ValueError, match="within 8 A"):
        native.select(data, data, native.graph(SOURCE), row)
    assert row["nonwater"] == 5 and row["waters"] == 62
    assert row["internal"] == 1


def test_six_only_and_symmetric_readback():
    data = SOURCE.read_bytes()
    atoms = native.inventory(data)
    site = next(k[:3] for k, l in atoms.items() if l[17:20] == b"ARG")
    mask = {(*site, n) for n in native.NAMES}
    stripped = native.strip(data, mask)
    assert native.inventory(stripped) == {k: v for k, v in atoms.items() if k not in mask}
    for prefix in (b"HETATM", b"CONECT"):
        assert [l for l in data.splitlines() if l.startswith(prefix)] == [
            l for l in stripped.splitlines() if l.startswith(prefix)
        ]
    a, b = (*site, "NH1"), (*site, "NH2")
    scores = native.metrics(atoms, atoms | {a: atoms[b], b: atoms[a]}, site)
    assert scores["rmsd_A"] > 0 and scores["symmetric_A"] == 0


def test_reject_dangling_conect(tmp_path):
    path = tmp_path / "dangling.pdb"
    path.write_bytes(SOURCE.read_bytes() + b"\nCONECT    199999\n")
    with pytest.raises(ValueError, match="dangling CONECT"):
        native.graph(path)
