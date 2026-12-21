from scripts import probe_joint_dec21 as pilot


def candidate(i, weight, x):
    return i, weight, {"CG": (x, 0, 0)}, bytes([i])


def test_joint_soft_penalty_and_direct_veto():
    left = [candidate(0, 1, 0)]
    right = [candidate(1, 100, 1), candidate(2, 2, 2.6), candidate(3, 1, 4)]
    assert [r[2] for r in pilot.ranked(left, right)] == [3, 2]


def test_joint_images_both_and_no_fallback(monkeypatch):
    targets = [dict(site=["a", n, ""], names=["CG"]) for n in ("1", "2")]
    pools = [[candidate(0, 1, 0)], [candidate(2, 1, 5), candidate(1, 1, 4)]]
    seen = []

    def gap(source, data, mask):
        assert mask == {("a", n, "", "CG") for n in ("1", "2")}
        seen.append(data)
        return data[-1] - 1

    monkeypatch.setattr(pilot, "image_gap", gap)
    assert pilot.select(b"", targets, pools)["indices"] == [0, 2]
    assert seen == [b"\0\1", b"\0\2"]
    monkeypatch.setattr(pilot, "image_gap", lambda *_: None)
    assert "refusal" in pilot.select(b"", targets, pools)
