import math
from itertools import product

import numpy as np
import pytest
from scripts import dec22_methyl as m


def system():
    groups, coords, elements, adj = [], {"O": (0, 1.5, 2.1)}, {"O": "O"}, {"O": set()}
    for i, x in enumerate((0.0, 3.8)):
        c, a = f"C{i}", f"A{i}"
        hs = [f"H{i}{j}" for j in range(3)]
        groups.append((c, a, hs))
        coords[c], coords[a] = (x, 0.0, 0.0), (x, 0.0, -1.5)
        elements[c] = elements[a] = "C"
        adj[c], adj[a] = {a, *hs}, {c}
        for j, h in enumerate(hs):
            phi = i * math.pi + 2 * math.pi * j / 3
            coords[h] = (x + math.cos(phi), math.sin(phi), 0.36)
            elements[h] = "H"
            adj[h] = {c}
    return groups, coords, elements, adj


def test_joint_minimum_matches_direct_pair_enumeration():
    groups, coords, elements, adj = system()
    points, info = m.select(groups, coords, elements, adj)
    assert m.excluded("H00", adj) == {"A0", "C0", "H00", "H01", "H02"}

    def rotated(i, deg):
        x = coords[f"C{i}"][0]
        t = math.radians(deg)
        u, v = math.cos(t), math.sin(t)
        return [
            (x + u * (a - x) - v * b, v * (a - x) + u * b, z)
            for a, b, z in (coords[h] for h in groups[i][2])
        ]

    def score(degs):
        left, right = [rotated(i, d) for i, d in enumerate(degs)]
        cost = 0.04 * sum((d / 30) ** 2 for d in degs)
        for i, triplet in enumerate((left, right)):
            for h in triplet:
                for other, r in (("O", 1.52), (f"C{1 - i}", 1.70), (f"A{1 - i}", 1.70)):
                    cost += max(0, 1.2 + r - math.dist(h, coords[other])) ** 2
        return cost + sum(max(0, 2.4 - math.dist(a, b)) ** 2 for a, b in product(left, right))

    best = min(
        product(range(-45, 46, 3), repeat=2), key=lambda d: (score(d), sum(x * x for x in d), d)
    )
    assert tuple(info["phases"].values()) == best
    assert info["score"] == pytest.approx(score(best))
    assert info["zero"] == pytest.approx(score((0, 0)))
    assert info["score"] < info["zero"]
    for i, (_, _, hs) in enumerate(groups):
        np.testing.assert_allclose([points[h] for h in hs], rotated(i, best[i]), atol=1e-12)


def test_unhindered_stays_at_zero():
    groups, coords, elements, adj = system()
    coords = {k: v for k, v in coords.items() if k in m.excluded("H00", adj)}
    points, info = m.select(groups[:1], coords, elements, adj)
    assert info == dict(phases={"0": 0}, score=0.0, zero=0.0)
    for h, v in points.items():
        np.testing.assert_allclose(v, coords[h])


def test_comparison_retains_regression():
    clean = dict(geometry_ok=True, names_ok=True, issues="", clashes=0, probe_clashes=0)
    row = {prefix + k: str(v) for prefix in ("before_", "after_") for k, v in clean.items()}
    row["before_names_ok"] = "False"
    m.compare(row, dict(clean, probe_clashes=1))
    assert row["analytical_change"] == "loss"
    assert row["original_change"] == "same"
    assert row["failure"] == "probe_clashes"
