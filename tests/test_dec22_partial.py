import subprocess

import pytest
from scripts import dec22_partial as trial

from dvbfixer.ffutils.dat import DatRecord

SITE = ("a", "6", "B")
NAMES = ("CD", "NE", "CZ", "NH1", "NH2")
PARENT = b"".join(
    (f"ATOM  {i:5} {name:>4} ARG a   6B   {i:8.3f}   0.000   0.000"
     f"  1.00 20.00          {name[0]:>2}\n").encode()
    for i, name in enumerate(NAMES, 1)
)


@pytest.mark.parametrize("names", trial.MASKS)
def test_observation_and_ownership(names):
    snapshot = trial.masked(PARENT, SITE, names)
    expected = {(*SITE, n) for n in names}
    record = DatRecord(added_atoms=[
        dict(chain="a", resid="6", icode="B", atom=n, element=n[0], resname="ARG")
        for n in names
    ])
    trial.audit(snapshot, PARENT, record, expected)
    with pytest.raises(ValueError, match="observation"):
        trial.audit(snapshot, PARENT.replace(b"2.000", b"2.001"), record, expected)
    record.added_atoms.append(record.added_atoms[0])
    with pytest.raises(ValueError, match="ownership"):
        trial.audit(snapshot, PARENT, record, expected)


def test_timeout_separate_from_refusal(tmp_path, monkeypatch):
    def timeout(*args, **kwargs):
        raise subprocess.TimeoutExpired(args[0], kwargs["timeout"])

    monkeypatch.setattr(subprocess, "run", timeout)
    assert trial.run(dict(folder=str(tmp_path)))["status"] == "timeout"


def test_summary_uses_only_complete_pairs():
    rows = [
        dict(arm=arm, names=["CD"], snapshot_sha=key, status=status,
             rmsd=value, cd_offset=value, parent_cd_offset=0)
        for arm, key, status, value in (
            ("shared", "a", "accepted", 1),
            ("extended", "a", "accepted", 2),
            ("shared", "b", "accepted", 100),
            ("extended", "b", "refused", None),
        )
    ]
    result = trial.summarize(rows)["CD"]
    assert result["paired"] == 1
    assert result["shared"]["rmsd"]["median"] == 1
    assert result["extended"]["status"]["refused"] == 1


def test_patch_scoped_to_extended_worker(tmp_path, monkeypatch):
    cls = type(trial.authority("ARG", "ARG", "A", "1", ""))
    original = cls.constraints

    def refuse(folder):
        assert (cls.constraints is original) == (folder.name == "shared")
        raise ValueError("geometry")

    monkeypatch.setattr(trial, "build", refuse)
    for arm in reversed(trial.ARMS):
        assert trial.worker(tmp_path / arm) == dict(status="refused", reason="geometry")
        assert cls.constraints is original
