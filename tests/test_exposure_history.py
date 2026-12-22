import pytest
from scripts import exposure_history as history


@pytest.fixture
def cached(tmp_path, monkeypatch):
    sha = history.local.sha
    src = tmp_path / "source"
    src.write_bytes(b"mask")
    case = dict(input=src, source_sha=sha(b"mask"), label="case")
    panel = dict(case=case, poses={"1": b"pose", "2": b"other"})
    monkeypatch.setattr(history.local, "staged_bytes", lambda case, source, pose: pose)
    prior = tmp_path / "old"
    (prior / "shared-heavy").mkdir(parents=True)
    (prior / "input.pdb").write_bytes(b"pose")
    row = {}
    for ext in ("pdb", "dat"):
        (prior / "shared-heavy" / f"prepared.{ext}").write_bytes(ext.encode())
        row[f"{ext}_sha"] = sha(ext.encode())
    return panel, prior, {(case["source_sha"], "case", sha(b"pose")): (prior, row)}


def test_only_identical_stage_reused(tmp_path, cached):
    panel, prior, cache = cached
    assert not history.reuse(tmp_path, panel, "2", cache)["reused"]
    assert not (tmp_path / "case/2").exists()
    assert history.reuse(tmp_path, panel, "1", cache)["reused"] == str(prior)
    assert (tmp_path / "case/1").resolve() == prior


@pytest.mark.parametrize("file", ["input.pdb", "shared-heavy/prepared.pdb", "shared-heavy/prepared.dat"])
def test_changed_cache_refused(tmp_path, cached, file):
    panel, prior, cache = cached
    (prior / file).write_bytes(b"changed")
    with pytest.raises(ValueError):
        history.reuse(tmp_path, panel, "1", cache)
    assert not (tmp_path / "case/1").exists()


def test_replay_checks_freeze_before_cache(tmp_path):
    history.save(tmp_path / "freeze.json", {})
    with pytest.raises(ValueError, match="incomplete freeze"):
        history.replay(tmp_path)
