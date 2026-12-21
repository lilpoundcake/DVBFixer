import numpy as np
from scripts import trial_plane_grid as trial


def test_threshold_and_preserved_frame():
    pose = dict(CD=[0, 1, 0.4], CG=[-1, 1, 1], NE=[0, 0, 0], CZ=[1, 0, 0],
                NH1=[2, 1, 0], NH2=[2, -1, 0])
    assert trial.correct(pose)[0] is pose
    pose["CD"][-1] = 0.401
    revised, before, after = trial.correct(pose)
    assert before > 0.4 and after < 0.01
    assert {k for k in pose if pose[k] != revised[k]} == {"NH1", "NH2"}
    assert trial.correct(revised)[0] is revised


def test_rank_uses_original_indices_and_retains_refusal(monkeypatch):
    points = np.arange(54).reshape(3, 6, 3)
    assert trial.rank(points, [], None, None, None) == (None, [])
    monkeypatch.setattr(trial.pilot_contacts, "atoms", lambda data: {})

    def features(selected, env, site):
        np.testing.assert_array_equal(selected, points[[1, 2]])
        return np.ones((2, 1, 1, 1))

    monkeypatch.setattr(trial.pilot_contacts, "features", features)
    assert trial.rank(points, [1, 2], None, None, 1) == (1, [1, 1])
