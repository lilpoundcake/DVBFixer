import pytest
from scripts import next_arg_rank as rank


def job():
    case = dict(label="test", source_sha="abc", input="masked", targets=[], parent="forbidden")
    panel = dict(case=case, poses={str(i): i for i in range(6)})
    row = dict(
        case="test", source_sha="abc", clear=list(range(6)), scores=[8, 10, 10, 9, 7, 6], index=1
    )
    return panel, row


@pytest.mark.parametrize("reject_all", [False, True])
def test_blind_selection(tmp_path, monkeypatch, reject_all):
    seen = []

    def refine(case, pose, log, *, root):
        assert set(case) == {"input", "source_sha", "targets"}
        assert (root / "starts").is_dir()
        seen.append(pose)
        if reject_all or pose == 2:
            log.update(issues=["images"])
            raise ValueError("images")
        log.update(candidate=pose, after=[0, 0, {1: 1, 3: 0.25}.get(pose, 0)])
        return pose

    monkeypatch.setattr(rank, "ROOT", tmp_path)
    monkeypatch.setattr(rank.local, "refine", refine)
    pick, entry = rank.select(job())
    assert seen == [1, 2, 3, 0, 4]
    assert pick["index"] == ("" if reject_all else "3")
    assert entry["poses"] == ({} if reject_all else {"3": 3})
    assert bool(pick["refusal"]) == reject_all


@pytest.mark.parametrize(
    "change", [{"index": 2}, {"scores": [0]}, {"scores": [float("nan")] * 6}, {"clear": [1] * 6}]
)
def test_invalid_radial_log(change):
    panel, row = job()
    with pytest.raises(ValueError):
        rank.shortlist(row | change, panel["poses"])


def test_changes_use_mutual_broad_only():
    row = dict(case="a", pdb_sha="abc", after_failed="", sym_rmsd="1")
    old = {"x": row, "y": dict(row, pdb_sha=""), "z": dict(row, after_failed="images")}
    new = {k: dict(row, sym_rmsd="1.25") for k in old}
    assert rank.changes(old, new) == dict(
        mutual=1, improved=0, equal=0, regressions={"a": 0.25}, median_delta=0.25
    )
