"""Archive admission and isolated restore, without scientific dependencies."""

import hashlib
import importlib.util
import io
from pathlib import Path
import tarfile

import pytest


SPEC = importlib.util.spec_from_file_location(
    "restore_research_study",
    Path(__file__).resolve().parents[1] / "scripts/restore_research_study.py",
)
assert SPEC and SPEC.loader
restore = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(restore)


def archive_bytes(names, *, link=False):
    buffer = io.BytesIO()
    with tarfile.open(fileobj=buffer, mode="w:gz") as archive:
        for name in names:
            info = tarfile.TarInfo(name)
            if link:
                info.type = tarfile.SYMTYPE
                info.linkname = "/etc/passwd"
                archive.addfile(info)
            else:
                info.size = 3
                archive.addfile(info, io.BytesIO(b"abc"))
    return buffer.getvalue()


def row(name="tmp/study/result.json"):
    return {"path": name, "size": 3, "sha256": hashlib.sha256(b"abc").hexdigest()}


def test_restore_readback(tmp_path):
    item = row()
    destination = tmp_path / "restored"
    result = restore.restore_payload(archive_bytes([item["path"]]), [item], destination)
    assert result == [item]
    assert (destination / item["path"]).read_bytes() == b"abc"


@pytest.mark.parametrize("name", ["../escape", "/absolute", "a/../b", "a\\b", "a//b"])
def test_unsafe_path_refused(tmp_path, name):
    with pytest.raises(ValueError, match="Unsafe"):
        restore.restore_payload(archive_bytes([name]), [row(name)], tmp_path / "out")
    assert not (tmp_path / "out").exists()


@pytest.mark.parametrize("case", ["symlink", "duplicate", "missing", "extra", "hash", "size"])
def test_invalid_archive_refused_before_writing(tmp_path, case):
    item = row()
    names = [item["path"]]
    if case == "duplicate":
        names *= 2
    elif case == "missing":
        names = []
    elif case == "extra":
        names.append("tmp/study/other")
    elif case == "hash":
        item["sha256"] = "0" * 64
    elif case == "size":
        item["size"] = 4
    with pytest.raises(ValueError):
        restore.restore_payload(
            archive_bytes(names, link=case == "symlink"), [item], tmp_path / "out"
        )
    assert not (tmp_path / "out").exists()


def test_existing_destination_untouched(tmp_path):
    item = row()
    with pytest.raises(FileExistsError):
        restore.restore_payload(archive_bytes([item["path"]]), [item], tmp_path)
    assert list(tmp_path.iterdir()) == []
