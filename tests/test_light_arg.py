import numpy as np
import pytest
from openmm import app
from scipy.spatial.transform import Rotation
from scripts import light_arg as light
from scripts import light_arg_seed as ccd
from scripts.dec22_refine import rotate

SITE = ("a", "82", "B")


@pytest.fixture
def staged():
    graph = light.authority("ARG", "ARG", *SITE).state.graph
    records = []
    for atom in graph.atoms:
        if atom.element == "H":
            continue
        fields = "".join(f"{x:8.3f}" for x in atom.ideal_position)
        records.append(
            f"ATOM  {len(records) + 1:5} {atom.name:>4} ARG a  82B   {fields}  1.00  0.00          {atom.element:>2}  \n"
        )
    return "".join(records).encode()


def extra(element="O", x=1.5, res="UNK"):
    return (
        f"HETATM  999   X1 {res} A  82B   {x:8.3f}   1.200   1.400  1.00  0.00          {element:>2}  \n"
    ).encode()


def test_torque_matches_difference_and_rotates_with_frame(staged):
    frame, cuts, fixed, *_ = light.environment(staged + extra(), SITE)
    transform, _, fun = light.objective(frame, cuts, fixed)
    x = np.linspace(-0.75, 0.8, 10) * light.LIMIT
    eps = 1e-6
    numerical = np.array([(fun(x + h)[0] - fun(x - h)[0]) / (2 * eps) for h in np.eye(10) * eps])
    np.testing.assert_allclose(fun(x)[1], numerical, atol=2e-6)
    R = Rotation.from_rotvec([0.2, -1, 0.3])
    moved = {n: R.apply(v) + 2 for n, v in frame.items()}
    other, _, other_fun = light.objective(moved, cuts, R.apply(fixed) + 2)
    np.testing.assert_allclose(other(x)[0], R.apply(transform(x)[0]) + 2, atol=1e-12)
    np.testing.assert_allclose(other_fun(x)[1], fun(x)[1], atol=1e-10)
    x[4:] = 0
    heavy = rotate(frame, np.rad2deg(x[:4]))
    rebuilt = heavy | light.place(heavy, "ARG")
    np.testing.assert_allclose(transform(x)[0], [rebuilt[n] for n in light.MOVING], atol=1e-12)


def test_opaque_oxygen_and_cutoff(staged):
    i = light.MOVING.index("HE")

    def cutoff(line):
        return light.environment(staged + line, SITE)[1][i, -1]

    assert cutoff(extra()) == pytest.approx(2.52)
    assert cutoff(extra(res="HOH")) == pytest.approx(1.85)
    assert (
        light.environment(staged + extra("XX", 100), SITE)[1].shape
        == light.environment(staged, SITE)[1].shape
    )


def test_no_system_or_environment_preparation(staged, monkeypatch):
    def fail(*args, **kwargs):
        pytest.fail("unexpected full-system operation")

    monkeypatch.setattr(app.ForceField, "createSystem", fail)
    monkeypatch.setattr(app.Modeller, "addHydrogens", fail)
    data = staged + extra()
    result = light.optimize(data, SITE)
    assert result["output"].endswith(extra())
    assert result["after"] <= result["before"]
    assert len(result["hydrogens"]) == 11
    for a, b in zip(data.splitlines(), result["output"].splitlines(), strict=True):
        if a[12:16].decode().strip() in light.NAMES:
            assert a[:30] + a[54:] == b[:30] + b[54:]
        else:
            assert a == b


@pytest.mark.parametrize(
    ("suffix", "reason"),
    [
        (extra("XX"), "element"),
        (extra("ZN"), "metal"),
        (extra() + b"CONECT    1  999\n", "target CONECT"),
        (b"CONECT    1  999\n", "dangling"),
        (extra() + extra().replace(b"999", b"888"), "ambiguous"),
    ],
)
def test_uncertain_local_context_refused(staged, suffix, reason):
    with pytest.raises(ValueError, match=reason):
        light.optimize(staged + suffix, SITE)


def test_ccd_frame_and_absolute_chi(staged):
    source = b"".join(
        line for line in staged.splitlines(True) if line[12:16].decode().strip() not in light.NAMES
    )
    with pytest.raises(ValueError, match="masked"):
        ccd.seed(staged, SITE)
    pose = ccd.seed(source, SITE)
    assert sorted(pose) == light.NAMES
    target = dict(site=list(SITE), res="ARG", names=light.NAMES)
    data = ccd.staged_bytes(dict(targets=[target]), source, pose)
    frame, _, _, _, atoms = light.environment(data, SITE)
    anchors = {n: atoms[n].position for n in ("N", "CA", "CB")}
    phase = ccd.angles(frame | anchors)
    transform, _ = light.kinematics(frame)
    for wanted in ([-60, 60, 180, -60], [180, -60, 60, 180]):
        p = transform(np.r_[np.deg2rad(wanted - phase), np.zeros(6)])[0]
        measured = ccd.angles(anchors | dict(zip(light.MOVING, p, strict=True)))
        np.testing.assert_allclose((measured - wanted + 180) % 360 - 180, 0, atol=1e-10)
