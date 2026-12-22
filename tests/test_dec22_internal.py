import json

import numpy as np
import pytest
from scripts import dec22_internal as pilot


def test_internal_graph():
    pairs = {(a, b): (w, r) for a, b, w, r in pilot.PAIRS}
    assert len(pairs) == len(pilot.PAIRS) == 164
    assert ("CG", "HG2") not in pairs
    assert ("HG2", "HG3") not in pairs
    assert ("HG2", "NE") in pairs
    assert pairs["HG2", "NE"][0] == 0.5
    assert pairs["HG2", "NH1"][0] == 1
    assert pairs["HD2", "HG3"] == (0.5, 2.4)
    assert pairs["HE", "O"] == (1, 1.89)
    assert pairs["HA", "HB2"][0] == 0.5
    assert pairs["H", "HB3"][0] == 1


def test_overlap_changes_pick_before_reference(monkeypatch, tmp_path):
    case = dict(label="a", source_sha="a", input="masked",
                targets=[dict(res="ARG", names=pilot.NAMES, site=["a", "1", ""])])
    poses = {str(i): dict.fromkeys(pilot.NAMES, [i, 0, 0]) for i in (3, 2, 1)}
    grid = {"a": dict(case=case, poses=poses),
            "b": dict(case=dict(case, source_sha="b", label="b"), poses={})}
    monkeypatch.setattr(pilot, "checked", lambda path, digest: {"masked": b""}[path])
    monkeypatch.setattr(pilot, "anchors", lambda *_: {"CA": None, "CB": None})
    monkeypatch.setattr(pilot, "PAIRS", (("HG2", "NH1", 1, 2.75),))
    monkeypatch.setattr(pilot.arg, "place", lambda *_: {"HG2": np.zeros(3)})
    monkeypatch.setattr(pilot.pilot_contacts, "atoms", lambda _: [])
    counts = np.array([4, 2.25, 0])[:, None, None, None]
    monkeypatch.setattr(pilot.pilot_contacts, "features", lambda *_: counts)
    pilot.freeze(tmp_path, grid, 1)
    row, = json.loads((tmp_path / "blind.json").read_bytes())
    assert row["scores"] == [-8.25, 0, 0]
    assert row["index"] == 2
    refusal, = json.loads((tmp_path / "refusals.json").read_bytes())
    assert refusal["reason"] == "empty pool"
    with pytest.raises(FileExistsError):
        pilot.freeze(tmp_path, grid, 1)
