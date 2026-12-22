import pytest
from scripts import next_arg_rank_transfer as transfer


def test_corrected_only_numeric_tie_order():
    entry = {
        "corrected": {"10": "10", "2": "p2"},
        "poses": {"2": "raw", "p2": "corrected", "10": "same", "short": "guarded"},
    }
    assert list(transfer.corrected(entry).items()) == [("2", "corrected"), ("10", "same")]


@pytest.mark.parametrize("mapping", [{}, {"1": "refined"}, {"3": "p4"}])
def test_invalid_mapping(mapping):
    with pytest.raises(ValueError):
        transfer.corrected({"corrected": mapping})


def test_reuse_requires_matching_stage_and_verified_output(tmp_path, monkeypatch):
    old = tmp_path / "old"
    root = tmp_path / "new"
    root.mkdir()
    monkeypatch.setattr(transfer, "OLD", old)
    monkeypatch.setattr(transfer, "ROOT", root)
    monkeypatch.setattr(transfer.rank.local, "staged_bytes", lambda *args: b"stage")
    source = tmp_path / "mask"
    source.write_bytes(b"mask")
    digest = transfer.sha(b"mask")
    panel = dict(case=dict(input=source, source_sha=digest, label="A"), poses={"5": {}})
    folder = old / "A" / "refined"
    (folder / "shared-heavy").mkdir(parents=True)
    (folder / "input.pdb").write_bytes(b"stage")
    row = dict(case="A", source_sha=digest, index="refined", staged_sha=transfer.sha(b"stage"))
    for ext in ("pdb", "dat"):
        (folder / "shared-heavy" / f"prepared.{ext}").write_bytes(ext.encode())
        row[f"{ext}_sha"] = transfer.sha(ext.encode())
    assert transfer.reuse(panel, "5", [dict(row, staged_sha="other")]) is None
    with pytest.raises(ValueError):
        transfer.reuse(panel, "5", [dict(row, dat_sha="changed")])
    assert transfer.reuse(panel, "5", [row]) == str(folder)
    link = root / "A" / "5"
    assert link.is_symlink() and link.resolve() == folder.resolve()
