"""Private controls; archive-dependent checks require the retained six masks."""

import json
from pathlib import Path

import pytest
from scripts import ccd_fast as fast


@pytest.fixture
def mask():
    root = Path("tmp/light-seed-01")
    if not root.exists():
        pytest.skip("private six-mask archive unavailable")
    frozen = json.loads((root / "freeze.json").read_bytes())
    grid = json.loads(fast.panel.checked(root / "grid.json", frozen["grid.json"]))
    logs = json.loads(fast.panel.checked(root / "trace.json", frozen["trace.json"]))
    row = logs[0]
    d = row["source_sha"]
    case = grid[d]["case"]
    (target,) = case["targets"]
    return fast.panel.checked(case["input"], d), tuple(target["site"]), row


def test_local_binding():
    with pytest.raises(ValueError, match="dependencies"):
        fast._bind(fast.light.optimize, unknown=None)
    original = fast.light.environment
    local = fast._bind(fast.light.optimize, environment=None)
    assert local.__globals__["environment"] is None
    assert fast.light.environment is original


def test_search_no_path_cache(mask):
    source, site, row = mask
    before = fast.geometry.topology.cache_info()
    attempts, best, output = fast.search(source, site)
    assert fast.geometry.topology.cache_info() == before
    assert len(attempts) == 5
    for a, b in zip(attempts, row["attempts"], strict=True):
        for key in ("index", "candidate", "hydrogens", "issues", "start_sha", "output_sha"):
            assert a[key] == b[key]
    assert (best["index"] if best else "") == row["index"]
    assert fast.panel.sha(output) == best["output_sha"] if best else output is None


def test_bad_start_bond(mask, monkeypatch):
    source, site, _ = mask
    grid = fast._grid

    def broken(*args):
        starts = grid(*args)
        first = starts[0][-1]
        first["CG"] = first["CD"]
        return starts

    monkeypatch.setattr(fast, "_grid", broken)
    with pytest.raises(ValueError, match="invalid staged chain"):
        fast.search(source, site)


def test_reject_modified_output(mask, monkeypatch):
    source, site, _ = mask
    optimize = fast.light.optimize

    def corrupt(data, site):
        result = optimize(data, site)
        result["output"] += b"REMARK altered\n"
        return result

    # Inject after local dependency binding so that the real solver still runs.
    bind = fast._bind

    def intercept(fn, **deps):
        if fn is optimize:
            return corrupt
        return bind(fn, **deps)

    monkeypatch.setattr(fast, "_bind", intercept)
    with pytest.raises(ValueError, match="staged pose mismatch"):
        fast.search(source, site)
