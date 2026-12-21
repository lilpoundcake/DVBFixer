import numpy as np
import pytest
from scripts.pilot_arg_h import HEAVY, NAMES, PARENTS, place, rewrite


@pytest.fixture
def frame():
    return {
        k: np.array(v, dtype=float)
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


def test_geometry_and_frame_equivariance(frame):
    p = place(frame, "ARG")
    assert p.keys() == NAMES
    rotation = np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
    transformed = place({k: rotation @ v + 7 for k, v in frame.items()}, "ARG")
    for parent, names in PARENTS.items():
        carbon = parent.startswith("C")
        for h in names:
            np.testing.assert_allclose(transformed[h], rotation @ p[h] + 7)
            assert np.linalg.norm(p[h] - frame[parent]) == pytest.approx(1.09 if carbon else 1.01)
            if not carbon:
                assert p[h][2] == 0
        if len(names) == 2:
            u, v = (p[h] - frame[parent] for h in names)
            assert u @ v / (u @ u) == pytest.approx(-1 / 3 if carbon else -0.5)
    assert p["HH12"][0] < p["HH11"][0]
    assert p["HH21"][0] < p["HH22"][0]


def test_reject_unsupported_or_singular(frame):
    for data, state in (
        (frame, "ARN"),
        (frame | {"HE": np.zeros(3)}, "ARG"),
        (frame | {"CA": frame["CB"]}, "ARG"),
        (frame | {"NH1": np.array([3, 0, 0])}, "ARG"),
        (frame | {"CD": [0, 0, np.nan]}, "ARG"),
    ):
        with pytest.raises(ValueError):
            place(data, state)


def test_old_coordinates_unused_and_exact_site(frame):
    def pdb(old):
        lines = []
        for n in sorted(HEAVY | NAMES | {"N", "C", "O", "H", "HA"}):
            fields = old if n in NAMES else "".join(f"{x:8.3f}" for x in frame.get(n, [0] * 3))
            lines.append(
                f"ATOM  {len(lines) + 1:5} {n:>4} ARG a  68B   {fields}  1.00  0.00          {n[0]:>2}  \n"
            )
        return "".join(lines).encode()

    site = ("a", "68", "B")
    other = pdb("?" * 24).replace(b"a  68B", b"A  68B")
    result = rewrite(other + pdb("?" * 24), site)
    assert result.startswith(other)
    assert result == rewrite(other + pdb("   9.000" * 3), site) == rewrite(result, site)
