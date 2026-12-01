import math
from dataclasses import replace

import pytest

from dvbfixer.chemical_reconstruction.cycle_ft1_contact_v2 import audit_face_contact_v2
from dvbfixer.chemical_reconstruction.cycle_s1_shape import audit_face_geometry

# Saved candidate 6, branch 12 gauged points, with the original canonical node
# order. Branch 13 has identical x and opposite y (zero remains zero).
THREE_FACE = (
    (0., 0.), (-0.6999999999999995, -1.2124355652982142),
    (-2.0999999999999983, -1.2124355652982142), (-2.799999999999998, -1.9984014443252818e-15),
    (-2.0999999999999988, 1.212435565298212), (-0.7000000000000001, 1.2124355652982124),
    (1.4000000000000008, 0.), (2.1000000000000005, -1.212435565298214),
    (1.4000000000000006, -2.4248711305964274), (6.661338147750939e-16, -2.4248711305964283),
    (2.1000000000000023, 1.2124355652982146), (3.5000000000000018, 1.2124355652982133),
    (4.200000000000001, -6.661338147750939e-16), (3.5000000000000004, -1.2124355652982146),
)
FACES = ((0, 1, 9, 8, 7, 6), (0, 5, 4, 3, 2, 1), (6, 7, 13, 12, 11, 10))
EXTERIOR = (0, 6, 10, 11, 12, 13, 7, 8, 9, 1, 2, 3, 4, 5)


@pytest.mark.parametrize("sign", [1, -1])
def test_saved_three_face_contact_changes_only_sat(sign):
    points = tuple((x, sign*y) for x, y in THREE_FACE)
    old = audit_face_geometry(points, FACES, scale=1.4, orientation=sign, exterior=EXTERIOR)
    new = audit_face_contact_v2(points, FACES, scale=1.4, orientation=sign, exterior=EXTERIOR)
    assert not old.passed and not old.disjoint_face_interiors
    assert new == replace(old, disjoint_face_interiors=True) and new.passed


@pytest.mark.parametrize(("left", "bottom", "disjoint"), [
    (1., 0., True), (1., 1., True), (math.nextafter(1., math.inf), 0., True),
    (math.nextafter(1., 0.), 0., False), (0., 0., False), (0.25, 0.25, False),
])
def test_exact_sign_including_single_step_and_containment(left, bottom, disjoint):
    side = .5 if left == .25 else 1.
    points = ((0., 0.), (1., 0.), (1., 1.), (0., 1.), (left, bottom),
              (left + side, bottom), (left + side, bottom + side), (left, bottom + side))
    audit = audit_face_contact_v2(points, ((0, 1, 2, 3), (4, 5, 6, 7)), scale=1.)
    assert audit.disjoint_face_interiors is disjoint
    if left == .25:
        assert audit.strict_face_containment
    if left == 1.:
        # Equal coordinates declared as distinct nodes still fail the identity/margin checks.
        assert audit.vertex_coincidence and not audit.passed


def test_non_parent_face_overlap_is_not_excused_by_contacts_with_middle():
    points = ((0., 0.), (1., 0.), (1., 1.), (0., 1.), (2., -2.), (3., -2.),
              (3., -3.), (3., -1.75))
    a, middle, b = (0, 4, 5, 1), (0, 1, 2, 3), (1, 6, 7, 2)
    for pair in ((a, middle), (middle, b)):
        assert audit_face_contact_v2(points, pair, scale=1.).disjoint_face_interiors
    audit = audit_face_contact_v2(points, (a, middle, b), scale=1.)
    assert audit.full_face_halfspaces and not audit.disjoint_face_interiors and not audit.passed


def test_concave_face_still_fails_before_exact_sat():
    points = ((0., 0.), (2., 0.), (.5, .5), (0., 2.), (3., 0.), (4., 0.), (3., 1.))
    faces = ((0, 1, 2, 3), (4, 5, 6))
    old = audit_face_geometry(points, faces, scale=1.)
    assert not old.full_face_halfspaces and audit_face_contact_v2(points, faces, scale=1.) == old
