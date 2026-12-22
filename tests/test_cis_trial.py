"""Synthetic masked ARG controls; no archived or prospective inputs required."""

import pytest
from scripts.cis_trial import guard, outcomes

SITE = ("a", "6", "B")
POSE = dict(
    CG=[0, 2, 0], CD=[0, 1, 0], NE=[0, 0, 0], CZ=[1, 0, 0], NH1=[2, -1, 0.1], NH2=[2, 1, 0.1]
)
OWNED = {(*SITE, n) for n in POSE}
GRAPH = {(*SITE, n): {(*SITE, "CZ")} for n in ("NH1", "NH2")}


def atom(i, n):
    return (
        f"ATOM  {i:5d} {n:^4} ARG a   6B      1.000   2.000   3.000  1.00 10.00"
        f"          {n[0]:>2}\n"
    ).encode()


SOURCE = b"".join(atom(i, n) for i, n in enumerate(("N", "CA", "C", "O", "CB"), 1))


def test_swap_only_coordinates_and_idempotent():
    new, swapped = guard(SOURCE, SITE, POSE, OWNED, GRAPH)
    assert swapped
    assert new == POSE | {"NH1": [2, 1, 0.1], "NH2": [2, -1, 0.1]}
    assert guard(SOURCE, SITE, new, OWNED, GRAPH) == (new, False)


@pytest.mark.parametrize("name", ["NH1", "NH2", "HH11", "HH22"])
def test_observation(name):
    with pytest.raises(ValueError, match="observations"):
        guard(SOURCE + atom(6, name), SITE, POSE, OWNED, GRAPH)


@pytest.mark.parametrize("name", ["NH1", "NH2"])
def test_external_and_unowned(name):
    k = (*SITE, name)
    with pytest.raises(ValueError, match="external"):
        guard(SOURCE, SITE, POSE, OWNED, GRAPH | {k: GRAPH[k] | {("A", "6", "B", "C")}})
    with pytest.raises(ValueError, match="unowned"):
        guard(SOURCE, SITE, POSE, OWNED - {k}, GRAPH)


@pytest.mark.parametrize("line", [b"LINK  ", b"CONECT    1    6"])
def test_unresolved_links(line):
    with pytest.raises(ValueError, match="linkage|CONECT"):
        guard(SOURCE + line, SITE, POSE, OWNED, GRAPH)


@pytest.mark.parametrize("point", [[2, 1, -0.1], [2, 0, 0], [2, float("nan"), 0]])
def test_ambiguous(point):
    with pytest.raises(ValueError):
        guard(SOURCE, SITE, POSE | {"NH1": point}, OWNED, GRAPH)


def test_expanded_contacts_and_refusals():
    row = dict(
        pdb_sha="p",
        after_failed="",
        after_site="1",
        after_local="0",
        after_wide="1",
        sym_rmsd="1",
        exact_rmsd="1.001",
    )
    assert outcomes(row, True)["quality"] == 0
    assert outcomes(row | {"after_wide": "0"}, True) == dict(
        broad=1, quality=1, sym_hit=1, exact_hit=0
    )
    assert not any(outcomes({"failed": "unpublished"}, True).values())
