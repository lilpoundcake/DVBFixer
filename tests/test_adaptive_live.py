import pytest
from scripts import adaptive_live as live


@pytest.mark.parametrize(
    ("scores", "expected"),
    [([], True), ([10, -5], True), ([0, 3, 1], False), ([1.001, 0, 3], True), ([4, 4, 0], True)],
)
def test_expand(scores, expected):
    assert live.expand(iter(scores)) is expected


@pytest.mark.parametrize(
    ("arm", "scores", "sizes"),
    [
        ("five", [], [5]),
        ("adaptive", [10, 0], [5, 10]),
        ("adaptive", [3, 0, 1], [5]),
        ("adaptive", [3, 2, 0], [5, 10]),
        ("fifteen", [3, 0, 1], [15]),
    ],
)
def test_batches(monkeypatch, arm, scores, sizes):
    ids = list(map(str, range(15)))
    calls = []

    def batch(source, site, rows, selected):
        calls.append(selected)
        fits = []
        for i in selected:
            j = int(i)
            valid = j < len(scores) or j >= 5
            score = scores[j] if j < len(scores) else 20
            fits.append(
                dict(
                    index=i,
                    issues=[] if valid else ["bad"],
                    score=score,
                    candidate=i.encode(),
                    output_sha=live.old.panel.sha(i.encode()),
                )
            )
        return fits

    monkeypatch.setattr(live, "weights", lambda: None)
    monkeypatch.setattr(live.old, "pool", lambda *_: [])
    monkeypatch.setattr(live, "plans", lambda _: {"five": ids[:5], "fifteen": ids})
    monkeypatch.setattr(live.old, "staged_bytes", lambda case, source, pose: pose)
    monkeypatch.setattr(live, "batch", batch)
    fits, best, result = live.search(b"masked", ("A", 1, ""), arm)
    assert list(map(len, calls)) == sizes
    assert [a["index"] for a in fits] == ids[: sum(sizes)]
    if sum(sizes) == 15:
        assert result == b"5"  # Stable tie across extension starts.
    elif scores:
        assert result == b"0"
    else:
        assert best is result is None


def test_compare_checks_refused_sha_and_winner():
    key = ("d", "five")
    row = dict(source_sha="d", arm="five", index="", staged_sha="")
    fits = [dict(index="0", issues=["images"], output_sha="a")]
    attempts = {key: [dict(position="1", index="0", issues="images", staged_sha="a", score="")]}
    winners = {key: row}
    live.compare(row, fits, attempts, winners)
    with pytest.raises(ValueError, match="winner"):
        live.compare(row | {"staged_sha": "b"}, fits, attempts, winners)
    fits[0]["output_sha"] = "b"
    with pytest.raises(ValueError, match="attempt"):
        live.compare(row, fits, attempts, winners)
