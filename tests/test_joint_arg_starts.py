import pytest
from scripts.joint_arg_starts import outcomes, starts, summary


def test_frozen_rank_and_rejection():
    attempts = [dict(index=str(i), candidate=i, issues=[], score=i) for i in range(5)]
    attempts[0] = dict(index="0", issues=["images"], refusal="images")
    trace = dict(case="mask", source_sha="a", index="2", attempts=attempts)
    panel = dict(case=dict(label="mask", source_sha="a"), poses={"old": 2})
    rows = list(starts(panel, trace, "old"))
    assert [r["index"] for r in rows] == ["", "r2", "r3", "r4", "r5"]
    assert [r["start"] for r in rows if r["selected"]] == ["2"]
    panel["poses"]["old"] = 4
    with pytest.raises(ValueError, match="selection drift"):
        list(starts(panel, trace, "old"))


def test_opposing_losses_do_not_make_a_joint_hit():
    base = dict(
        case="mask",
        pdb_sha="p",
        failed="",
        after_failed="",
        before_site="1",
        after_site="1",
        wide=0,
        after_wide=1,
        sym_rmsd="1",
    )
    a = dict(base, selected=1, start="3")
    b = dict(base, selected=0, start="8", sym_rmsd="1.001", wide=1, after_wide=0)
    for r in (a, b):
        r.update(outcomes(r))
    result = summary([a, b])
    assert result["hit_only"] == result["clean_only"] == 1
    assert result["gained"] == result["lost"] == 1
    assert result["full"] == result["selected_full"] == 0
    b["sym_rmsd"] = "1"
    b.update(outcomes(b))
    result = summary([a, b])
    assert result["full"] == 1 and result["selected_full"] == 0


@pytest.mark.parametrize("failure", [{"after_site": "0"}, {"after_failed": "geometry"}])
def test_clean_contacts_alone_are_insufficient(failure):
    row = dict(
        failed="",
        after_failed="",
        before_site="1",
        after_site="1",
        wide=0,
        after_wide=0,
        sym_rmsd="0.5",
    )
    assert outcomes(row | failure)["full"] == 0
