import pytest
from scripts.compare_grid_readback import compare
from scripts.summarize_long_pairs import paired, summarize


def rows():
    common = dict(
        case="test",
        section="long",
        depth="after-CB",
        parent_sha="p",
        source_sha="s",
        mask="SD,CE",
        residues="MET",
        target_ids="A:6:",
        published="True",
        shared="70",
        global_D="0",
        restored="True",
        targets_owned="True",
        dat_exact="True",
        fixed_all="True",
        exact_heavy="True",
        target_heavy_edges="True",
        target_stereo="True",
    )
    common["pass"] = "True"
    return [
        dict(common, arm="shared-heavy", sym_rmsd="0.5"),
        dict(common, arm="legacy", sym_rmsd="2.1"),
    ]


def test_unpublished_counts_as_loss_without_imputing_rmsd():
    a, b = rows()
    a.update(published="False", sym_rmsd="")
    result = summarize(list(paired([b, a])))
    assert result["lost_pass"] == ["test"]
    assert result["both_intact"]["n"] == 0
    assert result["both_passed"]["median_delta"] is None


def test_geometry_failure_kept_in_intact_comparison():
    a, b = rows()
    b["pass"] = "False"
    result = summarize(list(paired([a, b])))
    assert result["both_intact"]["over_two"] == [0, 1]
    assert result["both_passed"]["n"] == 0
    assert result["shared-heavy"]["passed_within_one"] == 1


def test_reject_incomparable_or_duplicate_masks():
    a, b = rows()
    for invalid in ([a], [a, b, b], [a, dict(b, mask="CE")], [a, dict(b, source_sha="q")]):
        with pytest.raises(ValueError):
            list(paired(invalid))


def test_extra_readback_compares_to_both_arms_without_dropping_missing_selection():
    a, b = rows()
    extra = dict(a, method="trial", published="False", sym_rmsd="")
    outputs = list(compare([a, b], [extra]))
    assert [r["against"] for r in outputs] == ["shared-heavy", "legacy"]
    assert all(r["lost_pass"] == ["test"] for r in outputs)
    with pytest.raises(ValueError, match="different parent"):
        list(compare([a, b], [dict(a, method="trial", parent_sha="other")]))
    with pytest.raises(ValueError, match="repeated selection"):
        list(compare([a, b], [extra, extra]))
