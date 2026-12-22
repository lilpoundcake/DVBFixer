import pytest
from scripts import arg_loss as loss


def pose(i, sym, wide=0):
    return dict(
        index=str(i),
        position=str(i),
        score="2",
        issues="",
        sym_rmsd=str(sym),
        pdb_sha="p",
        after_failed="",
        after_site="1",
        after_wide=str(wide),
    )


def test_boundary_quality_and_rank():
    far, blocked, full = pose(1, 1.001), pose(2, 1, 1), pose(3, 1)
    assert loss.classify([far])["outcome"] == "no_close"
    result = loss.classify([far, blocked])
    assert result["outcome"] == "close_no_full"
    assert result["close_failures"] == "2:probe:1"
    assert result["best_full_rank"] == ""
    result = loss.classify([far, blocked, full])
    assert result["outcome"] == "outranked"
    assert result["best_full_rank"] == 3
    assert loss.classify([full, far])["outcome"] == "success"


def test_failed_attempt_consumes_budget_and_ties_keep_order():
    attempts = [dict(issues="images"), pose(2, 2), pose(3, 1), dict(pose(4, 1), score="3")]
    assert [r["index"] for r in loss.rank(attempts, 3)] == ["2", "3"]
    assert loss.rank(attempts, 4)[0]["index"] == "4"


@pytest.mark.parametrize("key", ["source_sha", "index", "staged_sha"])
def test_identity_mismatch(key):
    row = dict(source_sha="s", index="12", staged_sha="h")
    with pytest.raises(ValueError, match="winner mismatch"):
        loss.verify(row, {**row, key: "changed"})


def test_archived_masks(tmp_path, monkeypatch):
    rows = loss.audit()
    assert len({(r["case"], r["starts"]) for r in rows}) == len(rows) == 102
    totals = list(loss.summary(rows))
    assert [tuple(r[k] for k in loss.OUTCOMES) for r in totals if r["panel"] == "all"] == [
        (19, 2, 3, 10),
        (17, 2, 3, 12),
        (15, 2, 4, 13),
    ]
    assert [r["success"] for r in totals if r["panel"] == "transfer"] == [4, 4, 4]
    for r in rows:
        assert r["passed"] + r["clash_only"] + r["images_only"] + r["both"] == r["starts"]
    monkeypatch.setattr(loss, "OUT", tmp_path)
    loss.save("masks.csv", rows)
    loss.save("summary.csv", totals)
    for name in ("masks", "summary"):
        assert (tmp_path / f"{name}.csv").read_bytes() == (
            loss.DOC / f"arg-loss-{name}-2026-12-22.csv"
        ).read_bytes()
    with pytest.raises(FileExistsError):
        loss.save("summary.csv", totals)
    with pytest.raises(ValueError, match="path"):
        loss.save("bad.csv", [{"case": "a/b"}])
