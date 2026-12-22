import openmm as mm
import pytest
from scripts.joint_arg_relax import NAMES, H, admitted, plane_force, render
from scripts.joint_arg_report import verify_pick

from dvbfixer.ffutils.dat import DatRecord


def test_only_new_side_atoms_mobile():
    site = ("a", "82", "B")
    target = dict(site=site, res="ARG", names=NAMES)
    names = [*NAMES, *sorted(H)]
    lines = [
        f"ATOM  {i:5} {n:>4} ARG a  82B      1.000   2.000   3.000  1.00  0.00          {n[0]:>2}  \n".encode()
        for i, n in enumerate(["CB", *names, "HA"], 1)
    ]
    record = DatRecord(
        added_atoms=[
            dict(chain="a", resid="82", icode="B", atom=n, resname="ARG", element=n[0])
            for n in [*names, "HA"]
        ]
    )
    raw = b"".join(lines)
    mobile = admitted(raw, lines[0], target, record)
    assert mobile == {(*site, n) for n in names}
    moved = render(raw, {k: (1.1234, 2, 3) for k in mobile})
    assert moved.startswith(lines[0]) and moved.endswith(lines[-1])
    assert moved.count(b"   1.123") == 17
    with pytest.raises(ValueError, match="ownership"):
        admitted(raw, lines[0] + lines[1], target, record)
    with pytest.raises(ValueError, match="observation"):
        admitted(raw, lines[0].replace(b"1.000", b"1.001"), target, record)
    record.added_atoms[0]["icode"] = ""
    with pytest.raises(ValueError, match="ownership"):
        admitted(raw, lines[0], target, record)


@pytest.mark.parametrize("value", [float("nan"), 10000, -1000])
def test_bad_coordinate(value):
    with pytest.raises(ValueError):
        render(b"", {("A", "1", "", "NZ"): (value, 1, 2)})


def test_plane_moves_with_atoms():
    system = mm.System()
    indices = {n: system.addParticle(1) for n in "NE NH1 NH2 HE HH11 HH12 HH21 HH22".split()}
    system.addForce(plane_force(indices))
    ctx = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
    for z in (0, 0.3):
        ctx.setPositions(
            [(0, 0, z), (0.2, 0, z), (0, 0.2, z), (0, 0, z + 0.01)] + [(0.1, 0.1, z)] * 4
        )
        energy = ctx.getState(getEnergy=True).getPotentialEnergy()
        assert energy.value_in_unit(mm.unit.kilojoule_per_mole) == pytest.approx(2.5)


def test_selection_rejects_drift_and_scored_refusals():
    starts = [dict(index=str(i), radial=5 - i, issues=[], after=1, score=1 - i) for i in range(5)]
    ref = dict(attempts=starts)
    verify_pick(ref, dict(attempts=starts, index="0"))
    with pytest.raises(ValueError, match="selection"):
        verify_pick(ref, dict(attempts=starts, index="1"))
    with pytest.raises(ValueError, match="shortlist"):
        verify_pick(ref, dict(attempts=starts[::-1], index="0"))
    starts[0]["issues"] = ["images"]
    with pytest.raises(ValueError, match="scored failed"):
        verify_pick(ref, dict(attempts=starts, index="0"))
