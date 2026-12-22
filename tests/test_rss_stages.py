import hashlib
import subprocess
import sys
from types import SimpleNamespace

import pytest
from scripts import rss_stages as study


@pytest.mark.parametrize("count,index,data", [(9, "8", b"a"), (10, "7", b"a"), (10, "8", b"b")])
def test_winner_identity(count, index, data):
    expected = {"index": "8", "staged_sha": hashlib.sha256(b"a").hexdigest()}
    study.verify(([None] * 10, {"index": "8"}, b"a"), expected)
    with pytest.raises(ValueError, match="winner"):
        study.verify(([None] * count, {"index": index}, data), expected)


def test_base_is_light():
    subprocess.run(
        [
            sys.executable,
            "-c",
            "import sys; from scripts import rss_stages; "
            "assert not {'numpy','scipy','openmm','scripts.ten_combined'} & sys.modules.keys()",
        ],
        check=True,
    )


@pytest.mark.parametrize("rep", (1, 2))
def test_stages_and_order(monkeypatch, rep):
    calls = []
    data = bytes(range(34))
    expected = {
        i: {"index": str(i), "staged_sha": hashlib.sha256(bytes([i])).hexdigest()} for i in data
    }

    def search(i, site):
        calls.append(i)
        return [None] * 10, {"index": str(i)}, bytes([i])

    monkeypatch.setattr(study, "inputs", lambda: ([(i, i, None) for i in data], expected))
    monkeypatch.setattr(study, "import_module", lambda _: SimpleNamespace(search=search))
    monkeypatch.setattr(study, "gc", SimpleNamespace(collect=lambda: None))
    rows = study.worker("stages", rep)
    assert [r[0] for r in rows] == ["base", *study.GROUPS, "combined", "inputs", "warm", "all34"]
    assert calls == [0, *(data if rep == 1 else data[::-1])]
    assert rows[-1][-1] == 34


def test_tracing_binds_local_copy():
    from scripts import ten_combined

    search = ten_combined.search
    fast = search.__globals__["fast"]
    orig = fast.geometry.topology
    samples = {"topology": [], "solver": []}
    traced = study.instrument(search, samples).__globals__["fast"]
    local = traced.search.__globals__
    assert local["geometry"].topology.__wrapped__ is not orig.__wrapped__
    light = fast.search.__globals__["light"]
    wrapped = local["_bind"](light.optimize, environment=light.environment)
    assert wrapped.__code__ is not light.optimize.__code__
    assert fast.geometry.topology is orig
    assert local["light"] is light
    assert fast.search.__globals__["_bind"] is fast._bind
