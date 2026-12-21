import csv
import json

import pytest
from scripts import probe_grid_fallback as fallback


@pytest.mark.parametrize(
    ("passing", "expected"),
    [({"3", "7"}, "crystal"), ({"7"}, "support"), ({"case"}, "shared"), (set(), "none")],
)
def test_frozen_fallback_order(tmp_path, monkeypatch, passing, expected):
    panel, grid, out = (tmp_path / d for d in ("panel", "grid", "out"))
    for location in (panel / "case", grid / "case/3", grid / "case/7"):
        folder = location / "shared-heavy"
        folder.mkdir(parents=True)
        for suffix in ("pdb", "dat"):
            (folder / f"prepared.{suffix}").write_text(location.name)
    source = panel / "case/input.pdb"
    source.write_text("masked")
    digest = fallback.sha(source.read_bytes())
    case = dict(label="case", input=str(source), source_sha=digest, targets=[{}])
    (panel / "plan.json").write_text(json.dumps([case]))
    (grid / "blind.json").write_text(
        json.dumps(
            [
                dict(case="case", method=k, index=i, source_sha=digest)
                for k, i in [("crystal", 3), ("support", 7)]
            ]
        )
    )

    def check(path, raw, target):
        assert raw == b"masked" and not (out / "blind.json").exists()
        return {"geometry": path.read_text() in passing}

    def evaluate(c, arm):
        assert (out / "blind.json").exists()
        assert (out / "case" / arm / "prepared.dat").read_text() in passing
        return {"published": True}

    monkeypatch.setattr(fallback, "baseline_readback", check)
    monkeypatch.setattr(fallback, "evaluate", evaluate)
    monkeypatch.setattr(fallback, "readback", lambda c, r: None)
    fallback.main(panel, grid, out)
    with (out / "verified.csv").open() as stream:
        (row,) = csv.DictReader(stream)
    assert row["selected"] == expected
    assert row["published"] == str(expected != "none")
