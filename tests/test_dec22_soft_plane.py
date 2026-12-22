import numpy as np
import pytest
from scripts import dec22_soft_plane as soft

from dvbfixer.ffutils.dat import DatRecord


def test_svd_distance_symmetric():
    pose = dict(NE=[0, 1, 0], CZ=[0, 0, 0], NH1=[-1, -1, .2],
                NH2=[1, -1, 0], CD=[0, 2, 1])
    normal = np.array([0, 0, 1])
    swapped = dict(pose, NH1=pose["NH2"], NH2=pose["NH1"])
    assert soft.distance(pose, normal) == pytest.approx(soft.distance(swapped, normal))
    assert soft.distance(pose, normal) == pytest.approx(-soft.distance(pose, -normal))


@pytest.mark.parametrize("name", ["CD", "NH1", "NH2", "CZ"])
def test_rejected_trial_preserves_baseline(tmp_path, monkeypatch, name):
    observed = b"ATOM      1   NE ARG A   1       1.000   2.000   3.000  1.00 20.00           N\n"
    generated = (f"ATOM      2 {name:>4} ARG A   1       3.000   2.000   3.000"
                 f"  1.00 20.00          {name[0]:>2}\n").encode()
    (tmp_path / "snapshot.pdb").write_bytes(observed)
    (tmp_path / "mask.json").write_text("[]")
    (tmp_path / "candidate.pdb").write_bytes(observed + generated)
    DatRecord(added_atoms=[dict(chain="A", resid="1", icode="", resname="ARG",
                                atom=name, element=name[0])]).save(tmp_path / "candidate.dat")
    row = dict(folder=str(tmp_path), site=["A", "1", ""], names=[name],
               snapshot_sha=soft.partial.sha(observed))

    def verify(path, record):
        if path.name == "proposal.pdb":
            assert b"9.000" in path.read_bytes()
            raise ValueError("stock audit failed")

    monkeypatch.setattr(soft, "verify_backbone", verify)
    monkeypatch.setattr(soft, "optimize", lambda *args: {name: (9, 2, 3)})
    dest = tmp_path / "soft"
    result = soft.select(row, dest)
    assert result["action"] == ("fallback" if name == "CD" else "unchanged")
    if name == "CD":
        assert result["stage"] == "audit"
    assert (dest / "candidate.pdb").read_bytes() == observed + generated
