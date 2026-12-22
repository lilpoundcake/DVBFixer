import json

import numpy as np
import pytest
from scripts import dec22_audit as audit
from scripts import dec22_backtrack as bt
from scripts import dec22_cpu as cpu
from scripts.dec22_audit import rmsd
from scripts.dec22_lengths import PAIRS, rescale
from scripts.dec22_plane_bounds import bound
from scripts.dec22_summary import metrics
from scripts.dec22_transfer import verify_freeze
from scripts.probe_arg_coverage import NAMES
from scripts.probe_grid_strict import sha


def test_missing_anchor_minimax_does_not_read_missing_position():
    points = dict(CZ=[0, 0, 0], NE=[1, 0, 0], NH2=[0, 1, 0], CD=[0, 0, 1])
    assert bound(points, {"NH1"}) == pytest.approx(1 / np.sqrt(2))
    assert bound(points, {"NH1", "NH2"}) == 0
    assert bound(dict(points, CD=[2, 2, 0]), {"NH1"}) == 0


def test_fixed_plane_cannot_be_repaired_by_terminal_atom():
    points = dict(CZ=[0, 0, 0], NE=[1, 0, 0], NH1=[0, 1, 0], CD=[0, 0, 0.2])
    assert bound(points, {"NH2"}) == pytest.approx(0.2)
    with pytest.raises(ValueError, match="degenerate"):
        bound(dict(points, NH1=[2, 0, 0]), {"NH2"})


def test_arg_symmetry_is_limited_to_terminal_pair():
    p = {n: [i, 0, 0] for i, n in enumerate(NAMES)}
    assert rmsd(p, dict(p, NH1=p["NH2"], NH2=p["NH1"])) == 0
    assert rmsd(p, dict(p, CG=p["CD"], CD=p["CG"])) == pytest.approx(np.sqrt(2 / 6))


def test_lengths_keeps_terminal_directions_and_rejects_partial_masks():
    pose = dict(
        CG=[0, 0, 0], CD=[1, 1, 1], NE=[2, 2, 1], CZ=[3, 2, 1], NH1=[4, 3, 1], NH2=[4, 1, 1]
    )
    revised = rescale(pose)
    for k in ("CG", "CD", "NE"):
        assert revised[k] == pose[k]
    for a, b in PAIRS:
        old = np.subtract(pose[b], pose[a])
        new = np.subtract(revised[b], revised[a])
        assert np.linalg.norm(new) == pytest.approx(1.34, abs=0.001)
        assert old @ new > 0 and np.linalg.norm(np.cross(old, new)) < 0.002
    with pytest.raises(ValueError, match="exact"):
        rescale({k: v for k, v in pose.items() if k != "NH1"})


def test_backtracking_rechecks_zero_step_and_requires_positive_gap(monkeypatch, tmp_path):
    source = tmp_path / "mask.pdb"
    source.write_bytes(b"mask")
    site = ("a", "1", "B")
    case = dict(input=str(source), source_sha=sha(b"mask"), targets=[dict(site=site)])
    pose = {n: [0.0, 0.0, 0.0] for n in NAMES}
    monkeypatch.setattr(
        bt, "inventory", lambda raw: {(*site, n): [0.0, 0.0, 0.0] for n in ("CA", "CB")}
    )
    monkeypatch.setattr(bt, "xyz", lambda p: p)
    monkeypatch.setattr(bt, "verify_stage", lambda *a: None)
    monkeypatch.setattr(bt, "pairs", lambda *a: None)
    monkeypatch.setattr(bt, "terms", lambda *a: [0])
    monkeypatch.setattr(bt, "rotate", lambda frame, angles: frame)
    monkeypatch.setattr(bt, "staged_bytes", lambda *a: b"stage")
    monkeypatch.setattr(bt, "offset", lambda p: 0)
    monkeypatch.setattr(bt, "audit", lambda *a: [])
    gaps = iter([-0.01, 0.0, 0.01])
    monkeypatch.setattr(bt, "image_gap", lambda *a: next(gaps))
    assert bt.step(case, pose, source, [1] * 4) == (pose, 0.125, 0.01)
    monkeypatch.setattr(bt, "image_gap", lambda *a: 0.0)
    assert bt.step(case, pose, source, [1] * 4) == (None, None, None)


def test_summary_counts_refusals_and_expanded_contacts():
    published = dict(
        case="first",
        source_sha="a",
        method="guarded",
        pdb_sha="hash",
        sym_rmsd="1",
        before_site="1",
        after_site="1",
        wide="1",
        after_wide="0",
        failed="",
        after_failed="",
    )
    refused = dict(case="second", source_sha="b", method="guarded", failed="no proposal")
    _, stats = next(metrics([published, refused]))
    assert (stats["planned"], stats["published"], stats["hits"]) == (2, 1, 1)
    assert stats["initial"]["hits"] == []
    assert stats["analytic"]["hits"] == ["first"]
    with pytest.raises(ValueError, match="duplicate"):
        list(metrics([published, published]))
    with pytest.raises(ValueError, match="incomplete"):
        list(metrics([published, refused, dict(published, method="legacy")]))


def test_frozen_choices_require_complete_hashes(tmp_path):
    manifest = tmp_path / "freeze.json"
    manifest.write_text("{}")
    with pytest.raises(ValueError, match="incomplete"):
        verify_freeze(tmp_path)
    files = ("grid.json", "choices.csv", "trace.json")
    for f in files:
        (tmp_path / f).write_bytes(b"frozen")
    manifest.write_text(json.dumps(dict.fromkeys(files, sha(b"frozen"))))
    verify_freeze(tmp_path)
    (tmp_path / "choices.csv").write_bytes(b"changed")
    with pytest.raises(ValueError, match="changed input"):
        verify_freeze(tmp_path)


def test_cpu_rejects_wrong_actual_threads(tmp_path, monkeypatch):
    def run(*args, **kwargs):
        assert kwargs["env"]["OPENMM_CPU_THREADS"] == "1"
        (tmp_path / "shared-heavy/platforms.json").write_text('[["CPU","2"]]')
        return cpu.subprocess.CompletedProcess(args, 0)

    monkeypatch.setattr(cpu.subprocess, "run", run)
    with pytest.raises(ValueError, match="unexpected H platform"):
        cpu.execute({"input": tmp_path / "masked.pdb"})


def test_parent_and_mask_checked_before_scoring(tmp_path, monkeypatch):
    parent = tmp_path / "parent"
    parent.write_bytes(b"changed")
    row = dict(case="sample", source_sha=sha(b"changed"), index="1")
    case = dict(
        label="sample",
        targets=[dict(site=["a", "1", "B"])],
        parent=parent,
        parent_sha=sha(b"parent"),
        input=parent,
        source_sha=row["source_sha"],
    )
    with pytest.raises(ValueError, match="changed input"):
        audit.verify(tmp_path, row, case)
    case["parent_sha"] = row["source_sha"]
    monkeypatch.setattr(audit, "inventory", lambda data: {})
    with pytest.raises(ValueError, match="unexpected parent edits"):
        audit.verify(tmp_path, row, case)


def test_edges_preserve_insertion_and_chain_case(monkeypatch):
    a, b, c = (("a", "1", "B", "C"), ("a", "1", "", "C"), ("A", "1", "B", "C"))
    graph = {a: {b}, b: {a, c}, c: {b}}
    monkeypatch.setattr(audit, "topology", lambda path: (None, None, graph))
    assert audit.edges("sample", {a, b}) == {(b, a)}
    assert audit.edges("sample", {a, b, c}) == {(b, a), (c, b)}
