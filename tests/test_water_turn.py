import numpy as np
import pytest
from scipy.spatial.distance import cdist
from scripts.water_turn import choose, eligible, rigid


def test_rigid_pair():
    p = np.array([[0.0, 0.0, 0.0], [0.957, 0.0, 0.0], [-0.24, 0.927, 0.0]])
    other = [[2.6, 0.0, 0.0], [0.0, 2.8, 0.0]]
    cut = [1.85, 1.82]
    q = choose(p, other, cut)
    assert rigid(p, q)
    assert np.array_equal(q, choose(p, other, cut))
    assert (cdist(q[1:], other) - cut).min() > 0.1
    assert choose(p, [[0.0, 0.0, 0.0]], [1.5]) is None
    q[2, 2] += 0.2
    assert not rigid(p, q)


@pytest.mark.parametrize(
    "problem", ["observed_h", "missing_owner", "new_o", "extra_atom", "extra_edge", "altloc"]
)
def test_only_unambiguous_water(problem):
    water = [("a", "4", "A", n) for n in ("O", "H1", "H2")]
    o, h, j = water
    atoms = {
        k: f"HETATM{n:5} {k[-1]:^4} HOH a   4A   {0.0:8.3f}{0.0:8.3f}{0.0:8.3f}{'':22}{k[-1][0]:>2}".encode()
        for n, k in enumerate(water, 1)
    }
    observed = {o: atoms[o]}
    owned = {h, j}
    graph = {o: {h, j}, h: {o}, j: {o}}
    assert eligible(water, atoms, observed, owned, graph)
    if problem == "observed_h":
        observed[h] = atoms[h]
    elif problem == "missing_owner":
        owned.remove(j)
    elif problem == "new_o":
        owned.add(o)
    elif problem == "extra_atom":
        atoms[*o[:3], "D"] = atoms[h]
    elif problem == "extra_edge":
        graph[h].add(("A", "4", "A", "O"))
    else:
        atoms[h] = atoms[h][:16] + b"B" + atoms[h][17:]
    assert not eligible(water, atoms, observed, owned, graph)
