import numpy as np
import pytest
from scripts.probe_polar_dec21 import buried, hbond, picks, readback, rmsd, roles


def test_virtual_h_and_acceptor_geometry():
    graph = {"N": {"CA", "C"}, "O": {"C2"}}
    xyz = dict(N=np.zeros(3), CA=np.array([-1., 1., 0.]), C=np.array([-1., -1., 0.]),
               O=np.array([3., 0., 0.]), C2=np.array([4., 0., 0.]))
    assert hbond("N", "O", xyz, graph)
    xyz["C2"][0] = 2.
    assert not hbond("N", "O", xyz, graph)
    xyz["C2"][0] = 5.
    xyz["O"][0] = 3.6
    assert not hbond("N", "O", xyz, graph)
    xyz["C2"][0] = -4.
    xyz["O"][0] = -3.
    assert not hbond("N", "O", xyz, graph)


def test_burial_and_roles():
    coords = np.vstack([np.zeros(3), np.eye(3), -np.eye(3)]) * 3.
    assert buried(0, coords, np.full(7, 3.))
    assert not buried(1, coords, np.full(7, 3.))
    assert roles("ARG", "NE") == (True, False, 1)
    assert roles("GLU", "OE2") == (False, True, -1)
    assert roles("HIE", "NE2") == (True, False, 0)
    assert roles("HID", "NE2") == (False, True, 0)
    assert roles("MET", "SD") == (False, False, 0)


def test_index_and_symmetry():
    rows = [dict(index=9, score=-1, packing=1), dict(index=2, score=-1, packing=1),
            dict(index=7, score=0, packing=-5)]
    assert picks(rows) == {"polar": 2, "packing": 7}
    target = dict(site=("a", "1", "B"), res="GLU")
    pose = dict(OE1=(1, 0, 0), OE2=(0, 0, 0))
    truth = {(*target["site"], "OE2"): pose["OE1"], (*target["site"], "OE1"): pose["OE2"]}
    assert rmsd(pose, truth, target) == 0


def test_wrong_pin_stops_before_readback(tmp_path):
    (tmp_path / "choices.json").write_text("{}")
    with pytest.raises(ValueError, match="choices digest"):
        readback(tmp_path, "tampered")
