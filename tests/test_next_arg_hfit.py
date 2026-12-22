import numpy as np
import pytest
from scripts.next_arg_hfit import LIMIT, NAMES, fit, frame
from scripts.pilot_arg_h import PARENTS, place, rewrite
from scripts.probe_grid_strict import inventory

from dvbfixer.ffutils.dat import DatRecord


@pytest.fixture
def heavy():
    return {
        k: np.array(v, float)
        for k, v in dict(
            CA=(-3, 1, 1),
            CB=(-2, 0, 1),
            CG=(-1, 0, 0),
            CD=(0, 1, 0),
            NE=(1, 0, 0),
            CZ=(2, 0, 0),
            NH1=(2.5, 1, 0),
            NH2=(2.5, -1, 0),
        ).items()
    }


def test_extreme_rotations_preserve_valence(heavy):
    start = place(heavy, "ARG")
    rotate = frame(heavy)
    np.testing.assert_allclose(rotate(np.zeros(12)), [start[h] for h in NAMES], atol=1e-12)
    for sign in (-1, 1):
        moved = dict(zip(NAMES, rotate(sign * LIMIT), strict=True))
        for n, names in PARENTS.items():
            before, after = (np.array([p[h] - heavy[n] for h in names]) for p in (start, moved))
            np.testing.assert_allclose(before @ before.T, after @ after.T)
            assert np.max(np.linalg.norm(after - before, axis=1)) < 0.11
            if n.startswith("N"):
                np.testing.assert_allclose(after[:, 2], 0)


def test_fit_repeated_and_unowned_refusal(heavy, tmp_path):
    site = ("a", "68", "B")
    lines = []
    for n in ["N", "C", "O", "H", "HA", *heavy, *NAMES]:
        fields = "".join(f"{x:8.3f}" for x in heavy.get(n, [-4, 1, 2]))
        lines.append(
            f"ATOM  {len(lines) + 1:5} {n:>4} ARG a  68B   {fields}  1.00  0.00          {n[0]:>2}  \n"
        )
    path = tmp_path / "prepared.pdb"
    raw = rewrite("".join(lines).encode(), site)
    path.write_bytes(raw)
    record = DatRecord(
        added_atoms=[
            dict(chain="a", resid="68", icode="B", atom=h, resname="ARG", element="H")
            for h in NAMES
        ]
    )
    record.save(path.with_suffix(".dat"))
    a, b = [tmp_path / tag / path.name for tag in ("a", "b")]
    first = fit(path, site, a)
    assert first == fit(path, site, b)
    assert first["initial"] > first["final"]
    assert a.read_bytes() == b.read_bytes()
    after = inventory(a.read_bytes())
    for k, line in inventory(raw).items():
        if k[-1] not in NAMES:
            assert after[k] == line
    record.added_atoms[0]["icode"] = ""
    record.save(path.with_suffix(".dat"))
    with pytest.raises(ValueError, match="unowned"):
        fit(path, site, tmp_path / "refused" / path.name)
