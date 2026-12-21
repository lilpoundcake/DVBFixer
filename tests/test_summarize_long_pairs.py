import pytest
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
