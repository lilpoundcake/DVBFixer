import math
from pathlib import Path

import numpy as np
from scripts.contact_rank import acceptors, compatible, contacts, matching, winners
from scripts.pilot_arg_h import place
from scripts.trial_summary import read


def test_best_matching_not_greedy():
    edges = np.array([[True, True], [True, False]])
    assert matching(edges) == matching(edges[::-1, ::-1]) == 2
    assert matching(edges[:, :1]) == matching(edges[:1]) == 1
    assert matching(edges[:, :0]) == 0


def test_closed_geometry_limits():
    limit = math.cos(math.radians(135))
    assert compatible(2.6, 1.6, limit) and compatible(3.5, 2.5, -1)
    assert not compatible(3.501, 2.1, -1)
    assert not compatible(2.7, 1.599, -1)
    assert not compatible(3.0, 2.1, limit + 1e-6)


def test_restricted_oxygen_set():
    site = ("a", "1", "")
    env = {
        (*site, "O"): (0, 2, b"ARG"),
        ("A", "1", "", "O"): (1, 2, b"ARG"),
        ("a", "1", "A", "OD1"): (2, 4, b"ASN"),
        ("a", "2", "", "OXT"): (3, 4, b"ALA"),
        ("a", "4", "", "O"): (4, 6, b"HOH"),
        ("a", "5", "", "OE1"): (5, 4, b"GLH"),
    }
    assert acceptors(env, site) == [1, 2]


def test_contact_bonus_is_symmetric():
    frame = dict(
        CA=(-4, 0, 0),
        CB=(-3, 0, 0),
        CG=(-3, 1, 0),
        CD=(-2, 1, 0),
        NE=(-1, 0, 0),
        CZ=(0, 0, 0),
        NH1=(0.7, 1.1, 0),
        NH2=(0.7, -1.1, 0),
    )
    h = place(frame, "ARG")
    oxy = [3 * h[k] - 2 * np.array(frame[n]) for k, n in (("HH11", "NH1"), ("HH22", "NH2"))]
    assert contacts(frame, oxy) == 2
    assert contacts(frame | dict(NH1=frame["NH2"], NH2=frame["NH1"]), oxy[::-1]) == 2
    assert contacts(frame, []) == 0


def test_winner_ties_preserve_shortlist_order():
    scores = [dict(source_sha="a", index=i, initial=2) for i in ("21", "1")]
    assert winners(scores, "initial")["a"] == (scores[0], 0)


def test_frozen_contact_scores_and_choices():
    docs = Path("docs/research")
    scores = read(docs / "contact-scores-2026-12-22.csv")
    choices = read(docs / "contact-winners-2026-12-22.csv")
    assert len({(r["source_sha"], r["index"]) for r in scores}) == 145
    assert len({(r["source_sha"], r["arm"]) for r in choices}) == 136
    for arm in ("initial", "initial_bonus", "refined", "refined_bonus"):
        for r in scores:
            radial = float(r["r0" if arm.startswith("initial") else "r1"])
            bonus = 2 * int(r["count"]) if arm.endswith("_bonus") else 0
            assert float(r[arm]) == radial - 4 * float(r["after"]) + bonus
        selected = winners(scores, arm)
        for row in choices:
            if row["arm"] == arm:
                w, margin = selected[row["source_sha"]]
                assert w["index"] == row["index"]
                assert w["staged_sha"] == row["staged_sha"]
                assert str(margin) == row["margin"]
