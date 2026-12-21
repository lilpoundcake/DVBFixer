import csv
import json

import numpy as np
import pytest
from scripts import pilot_soft as pilot


def test_planar_donors_and_terminal_symmetry():
    p = np.array([[[-2., 1., 0.], [-3., 1., 0.], [0., 0., 0.],
                   [-1., 0., 0.], [.5, .866, 0.], [.5, -.866, 0.]]])
    rays = list(pilot.donors(p))
    assert len(rays) == 5
    for n, ray in rays:
        np.testing.assert_allclose(np.linalg.norm(ray), 1)
        assert ray[0, 2] == 0
    n, ray = rays[1]
    o = n + 2.9 * ray
    swapped = p[:, [0, 1, 2, 3, 5, 4]]
    np.testing.assert_allclose(pilot.energy(p, o, ["O"]), pilot.energy(swapped, o, ["O"]))
    assert pilot.energy(p, o, ["O"])[0] < -1
    assert pilot.energy(p, n + 2 * ray, ["O"])[0] > 0


def test_freeze_before_missing_parent(monkeypatch, tmp_path):
    out = tmp_path / "run"
    case = dict(label="a", source_sha="a", parent_sha="x", parent=tmp_path / "absent")
    choices = iter([(dict(index=17), np.zeros((6, 3))), (dict(index=None), None)])
    monkeypatch.setattr(pilot, "select", lambda *args: next(choices))
    with pytest.raises(FileNotFoundError):
        pilot.run(out, [(None, None, case), (None, None, dict(case, source_sha="b"))])
    frozen = json.loads((out / "blind.json").read_text())
    assert [r["index"] for r in frozen["rows"]] == [17, None]


def test_refusal_retained(monkeypatch, tmp_path):
    out = tmp_path / "run"
    monkeypatch.setattr(pilot, "freeze", lambda *args: (None, {"clear": []}))
    pilot.run(out, [(None, None, dict(label="a", source_sha="b", parent_sha="x"))])
    assert json.loads((out / "blind.json").read_text())["rows"][0]["refusal"]
    assert list(csv.reader((out / "results.csv").read_text().splitlines()))[1] == ["a", "b", "", ""]
