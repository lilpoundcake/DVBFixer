"""Private final-only radial search controls."""

import pytest
from scripts import contact_fast as contact


@pytest.fixture(scope="module")
def changed():
    if not contact.ARCHIVE.exists():
        pytest.skip("private CCD ranking archive unavailable")
    trace = contact.rank.verify(contact.ARCHIVE)
    for case, source, site in contact.rank.masks():
        row = trace[case["source_sha"]]
        if row["winners"]["screen"] != row["winners"]["final"]:
            return source, site, row
    pytest.fail("missing radial decision change")


def test_changed_winner_and_replay(changed):
    source, site, row = changed
    before = contact.fast.geometry.topology.cache_info()
    environment = contact.light.environment
    timings = {}
    result = contact.search(source, site, timings)
    contact.verify(result, row, "final")
    assert contact.fast.geometry.topology.cache_info() == before
    assert contact.light.environment is environment
    assert timings["screen_ms"] > 0 and timings["radial_ms"] > 0
    attempts, best, _ = result
    assert best is max((a for a in attempts if not a["issues"]), key=lambda a: a["score"])
    attempts[0]["output_sha"] = "changed"
    with pytest.raises(ValueError, match="output_sha"):
        contact.verify(result, row, "final")


def test_no_clear_starts(changed, monkeypatch):
    source, site, _ = changed
    monkeypatch.setattr(contact.rank, "clear_indices", lambda *_: iter(()))
    monkeypatch.setattr(contact.rank, "features", lambda *_: pytest.fail("unexpected radial"))
    assert contact.search(source, site) == ([], None, None)


def test_screen_order_and_limit(monkeypatch):
    def clear(*args):
        yield from [1, 3, 5, 6, 8]
        pytest.fail("screen continued after five clear starts")

    monkeypatch.setattr(contact.rank, "clear_indices", clear)
    monkeypatch.setattr(contact.panel, "inventory", lambda _: {})
    monkeypatch.setattr(contact.rank, "atoms", lambda _: {})
    monkeypatch.setattr(
        contact.rank, "features", lambda *args: contact.np.zeros((5, *contact.weights().shape))
    )
    pose = dict.fromkeys(contact.light.NAMES, [0, 0, 0])
    grid = [(i % 2, i, (), pose) for i in reversed(range(81))]
    selected, radial = contact.shortlist(grid, b"", (), b"", {})
    assert [r[1] for r in selected] == [2, 6, 10, 12, 16]
    assert list(radial) == ["2", "6", "10", "12", "16"]
