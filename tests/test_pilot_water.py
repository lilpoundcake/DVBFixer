import numpy as np
from scripts.pilot_water import hydration, select


def test_donor_alignment_symmetry_and_single_contact_cap():
    s = np.sqrt(0.75)
    pose = np.array([[-1.5, s, 0], [-2, 1, 0], [0, 0, 0], [-1, 0, 0], [0.5, s, 0], [0.5, -s, 0]])
    poses = np.stack([pose, pose[[0, 1, 2, 3, 5, 4]]])
    aligned = pose[4] + [2.9, 0, 0]
    ne = pose[3] + 2.9 * np.array([-0.5, -s, 0])
    for waters in ([aligned], [ne], [aligned, ne]):
        np.testing.assert_allclose(hydration(poses, np.array(waters)), 1)
    for water in (pose[4] + [0, 0, 2.9], pose[4] + [4, 0, 0]):
        assert not hydration(poses, np.array([water])).any()
    points = np.stack([pose + 10, pose + 20, pose])
    for waters, expected in (([], 0), ([aligned], 2)):
        result = select(points, [0, 2], np.array(waters))
        assert result["control"] == 0
        assert result["water"] == expected
