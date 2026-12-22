"""Position-preserving audit and analytical coverage on synthetic rows."""

import pytest
from scripts.contact_all import METHODS, counts, match, positions
from scripts.pilot_arg_readback import selections


def test_positions_keep_refusal_and_zero_index():
    case = dict(label="mask", source_sha="d")
    ids = list("01234")
    trace = dict(
        lists={"final": ids},
        rows=[dict(index=i, initial=0, radial=0, clear=True) for i in ids],
        attempts={
            i: dict(index=i, issues=["images"] if i == "1" else [], candidate={}, output_sha=i)
            for i in ids
        },
    )
    poses, rows = positions(case, trace)
    grid = {"d": dict(case=case, poses=poses)}
    assert tuple(r["method"] for r in rows) == METHODS
    assert [next(selections(grid, [r]))[1] for r in rows] == ["0", "", "2", "3", "4"]
    assert "1" not in poses and rows[1]["issues"] == "images"
    trace["lists"]["final"] = ids[::-1]
    with pytest.raises(ValueError, match="shortlist"):
        positions(case, trace)


def test_match_rejects_substitution_and_stage_drift():
    a = dict(case="mask", method="position1", source_sha="d", index="", issues="images")
    r = dict(a, staged_sha="", pdb_sha="", failed="no proposal")
    match(r, a)
    with pytest.raises(ValueError, match="refusal"):
        match(dict(r, pdb_sha="x"), a)
    with pytest.raises(ValueError, match="selection"):
        match(dict(r, index="0"), a)
    with pytest.raises(ValueError, match="stage"):
        match(dict(r, index="0"), dict(a, index="0", issues="", output_sha="x"))


def test_full_uses_analytical_checks_and_counts_distinct_masks():
    r = dict(
        source_sha="d",
        index="0",
        pdb_sha="p",
        after_failed="",
        after_site="1",
        after_wide="0",
        sym_rmsd="1",
        failed="before",
        exact_rmsd="2",
    )
    rows = [
        r,
        dict(r, index="2"),
        dict(r, source_sha="b", sym_rmsd="1.00001"),
        dict(r, source_sha="c", after_failed="images"),
        dict(r, source_sha="c", after_site="0"),
        dict(r, source_sha="c", after_wide="1"),
        dict(r, source_sha="c", index="", pdb_sha="", sym_rmsd=""),
    ]
    assert counts(rows) == dict(
        masks=3,
        attempts=7,
        refused=1,
        admissible=6,
        published=6,
        quality=3,
        full=2,
        masks_quality=2,
        masks_full=1,
    )
