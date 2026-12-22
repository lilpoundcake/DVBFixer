from types import SimpleNamespace

import numpy as np
import pytest
from scripts import ccd_fast, ten_batch, ten_combined
from scripts.ccd_fast import _bind, light


def test_grid_bits():
    rng = np.random.default_rng(108)
    frame = {n: rng.normal(size=3) for n in sorted(light.HEAVY)}
    target = {"N": SimpleNamespace(position=rng.normal(size=3))}
    fixed = rng.normal(size=(129, 3))
    n = len(light.MOVING)
    cuts = np.triu(rng.uniform(0, 4, (n, n + len(fixed))), 1)
    phase = ccd_fast.baseline.angles(frame | {"N": target["N"].position})
    transform, score, _ = light.objective(frame, cuts, fixed)
    value = ten_batch._score(cuts, fixed)
    rows = []
    for i, (chi, p) in enumerate(ten_batch._poses(frame, phase)):
        ref = transform(np.r_[np.deg2rad(chi - phase), np.zeros(6)])[0]
        assert ref.tobytes() == p.tobytes()
        assert score(ref, np.zeros(10))[0].hex() == value(p).hex()
        rows.append((i, chi))
    assert len(rows) == 81
    grids = []
    for fn in (ccd_fast._grid, ten_batch._grid):
        _bind(fn, sorted=lambda raw: grids.append(raw) or raw)(frame, cuts, fixed, target)
    assert rows == [(i, chi) for _, i, chi, _ in grids[0]]
    assert repr(grids[0]) == repr(grids[1])


def test_coincident_guard_and_local_binding():
    score = ten_batch._score(np.array([[0.0, 1.0]]), np.zeros((1, 3)))
    with pytest.raises(ValueError, match="coincident"):
        score(np.zeros((1, 3)))
    fast = ten_batch.search.__globals__["fast"]
    control = ten_combined.search.__globals__["fast"]
    assert control._grid is ccd_fast._grid
    assert fast._grid is ten_batch._grid
    assert fast.search is control.search
