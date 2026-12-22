import numpy as np
import pytest
from scripts import exposure_panel as panel


def job(tmp_path):
    p = tmp_path / "input.pdb"
    p.write_bytes(b"mask")
    digest = panel.local.sha(p.read_bytes())
    case = dict(input=str(p), source_sha=digest, targets=[dict(site=["a", "1", "B"])])
    poses = {i: {n: [int(i), 0, 0] for n in panel.local.NAMES} for i in ("1", "2")}
    return dict(case=case, poses=poses), dict(
        source_sha=digest, index="1", clear=["1", "2"], scores=[3.0, 1.0]
    )


def test_adjustment_uses_only_mask_and_preserves_radial(tmp_path):
    original = job(tmp_path)

    def score(p, source, site, weights):
        assert p.shape == (2, 6, 3)
        assert source == b"mask" and site == ("a", "1", "B")
        return [1.0, 2.0]

    _, row = panel.adjusted(original, None, score)
    assert row["index"] == "2" and original[1]["index"] == "1"
    for bad in ([1.0], [1.0, np.nan]):
        with pytest.raises(ValueError, match="invalid exposure"):
            panel.adjusted(original, None, lambda *args: bad)
    (tmp_path / "input.pdb").write_bytes(b"changed")
    with pytest.raises(ValueError, match="changed input"):
        panel.adjusted(original, None, score)


@pytest.mark.parametrize("overlap, expected", [(0.399, "p2"), (0.4, "radial_step")])
def test_protection_uses_winning_start_and_shares_pose(tmp_path, monkeypatch, overlap, expected):
    inputs = job(tmp_path)
    entry = dict(poses={"1": {}, "p2": {}}, corrected={"1": "1", "2": "p2"})
    monkeypatch.setattr(
        panel.rank, "select", lambda j: (dict(index="2"), dict(poses={"2": {"CG": [4, 0, 0]}}))
    )

    def protect(case, pose, path):
        assert pose is inputs[0]["poses"]["2"]
        return overlap

    monkeypatch.setattr(panel, "protect", protect)
    for arm in panel.ARMS:
        indices, _ = panel.add_arm(tmp_path, entry, arm, inputs)
        assert indices == ["1", "radial_step", expected]


def test_no_fallback_on_failed_shortlist(tmp_path, monkeypatch):
    monkeypatch.setattr(panel.rank, "select", lambda j: (dict(index="", refusal="none"), {}))
    entry = dict(poses={}, corrected={"1": "1"})
    indices, log = panel.add_arm(tmp_path, entry, "radial", job(tmp_path))
    assert indices == ["1", "", ""] and log["refusal"] == "none"


def test_overlap_uses_maximum_and_rejects_nonfinite(monkeypatch):
    monkeypatch.setattr(panel.local, "MOVING", ["CG", "CD"])
    monkeypatch.setattr(panel.local, "place", lambda *a: {})
    frame = dict(CG=[0, 0, 0], CD=[4, 0, 0])
    contacts = (np.array([0, 1]), np.array([2, 2]), np.array([2.0, 2.0]), np.array([[1.5, 0, 0]]))
    assert panel.worst_overlap(frame, contacts) == pytest.approx(0.5)
    with pytest.raises(ValueError, match="nonfinite"):
        panel.worst_overlap(dict(frame, CG=[np.nan, 0, 0]), contacts)
