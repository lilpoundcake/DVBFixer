import numpy as np
from scripts.water_guard import protein_oxygen, strong


def test_strong_protection_follows_acceptor_not_h_name():
    water = np.array([[0, 0, 0], [0.957, 0, 0], [-0.24, 0.927, 0]])
    oxygen = np.array([[2.66, 0, 0], [3.6, 0, 0], [2.0, 1.9, 0.0]])
    assert strong(water, oxygen) == strong(water[[0, 2, 1]], oxygen) == {0}
    assert not strong(water * [1, -1, 1], oxygen[1:])
    assert not strong(-water, oxygen)


def test_only_supported_protein_oxygen():
    line = b"ATOM      1  OD1 ASP a  14       1.000   2.000   3.000  1.00  0.00           O  "
    k = ("a", "14", "", "OD1")
    assert protein_oxygen(k, line)
    for bad in (
        line.replace(b"  1.00 ", b"  0.50 "),
        line.replace(b"ASP", b"ASH"),
        line.replace(b"ATOM  ", b"HETATM"),
        line.replace(b" ASP", b"BASP"),
    ):
        assert not protein_oxygen(k, bad)
