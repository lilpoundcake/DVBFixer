import numpy as np
import pytest
from scripts import dec22_refine as pilot

FRAME = dict(zip(pilot.AXES, [
    (0, 0, 0), (1, 0, 0), (1, 1, 0), (2, 1, 1), (2, 2, 1),
    (3, 2, 1), (4, 3, 1), (4, 1, 1),
], strict=True))


def test_chi_preserves_anchors_and_terminal_frame():
    p = pilot.rotate(FRAME, [5, -12, 16, 25])
    for n in ("CA", "CB"):
        np.testing.assert_array_equal(p[n], FRAME[n])
    for i, a in enumerate(pilot.AXES):
        for b in pilot.AXES[i+1:]:
            if i >= 3 or pilot.AXES.index(b) <= i+2:
                assert np.linalg.norm(p[a]-p[b]) == pytest.approx(
                    np.linalg.norm(np.subtract(FRAME[a], FRAME[b])))
    assert not np.allclose(p["NH1"], FRAME["NH1"])
    assert pilot.offset(p) < 1e-10
    for center, names in pilot.PARENTS.items():
        for h in names:
            length = np.linalg.norm(pilot.place(p, "ARG")[h]-p[center])
            assert length == pytest.approx(1.09 if center.startswith("C") else 1.01)


def test_internal_contacts_exclude_three_bonds(monkeypatch):
    site = ("a", "2", "B")
    keys = [(*site, n) for n in FRAME]
    coords = dict(zip(keys, FRAME.values(), strict=True))
    adj = {k: set() for k in keys}
    for i in range(1, len(keys)):
        a, b = keys[i], keys[min(i-1, 5)]
        adj[a].add(b)
        adj[b].add(a)
    monkeypatch.setattr(pilot, "topology", lambda _: (coords, {k: k[-1][0] for k in keys}, adj))
    contacts = pilot.pairs("memory", site)
    i, j, _, _ = contacts
    pairs = [frozenset((pilot.MOVING[a], pilot.MOVING[b]))
             for a, b in zip(i, j, strict=True) if b < len(pilot.MOVING)]
    assert len(set(pairs)) == len(pairs)
    assert {"HG2", "NE"} not in pairs
    assert {"HG2", "CZ"} in pairs
    assert {"HG3", "HH21"} in pairs
    assert pilot.terms(FRAME, np.zeros(4), contacts)[0] > 0


def test_self_image_rejected_without_observed_neighbors():
    headers = (b"EXPDTA    X-RAY DIFFRACTION\n"
               b"CRYST1   10.000   20.000   20.000  90.00  90.00  90.00 P 1           1\n")
    atoms = (b"ATOM      1  CG  ARG A   1       0.000   0.000   0.000  1.00 10.00           C\n"
             b"ATOM      2  CD  ARG A   1       9.000   0.000   0.000  1.00 10.00           C\n")
    assert pilot.image_gap(headers, atoms, set(pilot.inventory(atoms))) < 0
