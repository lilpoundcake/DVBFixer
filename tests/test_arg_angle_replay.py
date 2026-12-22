import csv
import json
from pathlib import Path

import numpy as np
import pytest
from scripts import (
    arg_acceptor,
    arg_chi_coverage,
    arg_donor_angle,
    arg_image_budgets,
    arg_image_contacts,
)
from scripts.ten_bench import sha


def test_donor_boundaries_and_fractional_assignment():
    # Two weaker edges can jointly beat a single stronger one.
    angles = np.array([[180, 162], [162, 134]])
    no = np.full((2, 2), 3.0)
    ho = np.full((2, 2), 2.0)
    assert arg_donor_angle.match(no, ho, np.cos(np.deg2rad(angles))) == pytest.approx(
        (3, 2, 2, 1.2)
    )
    a = np.empty((5, 0))
    assert arg_donor_angle.match(a, a, a) == (0, 0, 0, 0)
    with pytest.raises(ValueError):
        arg_donor_angle.match(no, ho, ho * np.nan)


def test_scale_control_matches_total_bonus():
    group = [
        dict(binary=1, weighted=0.25, base=0, control=2),
        dict(binary=1, weighted=1, base=0, control=2),
    ]
    arg_donor_angle.score(group)
    assert group[0]["pick_scale"] and group[1]["pick_angle"]
    assert sum(r["angle"] for r in group) == sum(r["scale"] for r in group)


def test_images_require_verified_xray_cell():
    with pytest.raises(ValueError, match="X-ray"):
        arg_image_contacts.mates(b"", {}, ("A", "1", ""), [])


@pytest.mark.parametrize(
    "module,prefix,seal",
    [
        (
            arg_acceptor,
            "acceptor",
            "61804f09992cb69ae0b3876736eba8e7917fde3c266fcdf36e108d610aa0cd49",
        ),
        (
            arg_donor_angle,
            "donor-angle",
            "d0cba2487d7c16a3604a5c8815b871d73f7d8ff280741da8ed76ee25f33013d7",
        ),
        (
            arg_image_contacts,
            "image-contacts",
            "2698730a2d3424090d4db689c32a80e33b1c5828f3fb698dfa91e295fadb0c95",
        ),
    ],
)
def test_readback_and_digest(module, prefix, seal):
    def data(name, ext="csv"):
        return Path(f"docs/research/arg-{prefix}-{name}-2026-12-22.{ext}").read_bytes()

    raw = data("plan", "json")
    plan = json.loads(raw)
    assert sha(raw + data("choices")) == seal
    assert sha(Path(module.__file__).read_bytes()) == plan.get("code", plan.get("script"))
    choices = list(csv.DictReader(data("choices").decode().splitlines()))
    results = list(module.evaluate(choices))
    assert [{k: str(v) for k, v in r.items()} for r in results] == list(
        csv.DictReader(data("results").decode().splitlines())
    )
    if module is arg_acceptor:
        assert [{k: str(v) for k, v in r.items()} for r in module.summarize(results)] == list(
            csv.DictReader(data("summary").decode().splitlines())
        )
    with Path("docs/research/adaptive-fixed-2026-12-22.csv").open() as stream:
        controls = {r["source_sha"]: r for r in csv.DictReader(stream) if r["starts"] == "10"}
    for r in results:
        if r["arm"] in ("control", "refined_bonus"):
            ref = controls.pop(r["source_sha"])
            assert all(str(r[k]) == ref[k] for k in ("index", "staged_sha", "quality", "full"))
    assert not controls


def test_image_budget_replay(tmp_path):
    for name in ("plan.json", "choices.csv"):
        stem, suffix = name.split(".")
        (tmp_path / name).write_bytes(
            Path(f"docs/research/arg-image-budgets-{stem}-2026-12-22.{suffix}").read_bytes()
        )
    arg_image_budgets.report(
        tmp_path, "4437ca65941c9c1ae9fd15452fea8cbdb3fb70aec32f1341ecbf57b4ff2bfc56"
    )
    for name in ("results", "summary"):
        assert (tmp_path / f"{name}.csv").read_bytes() == Path(
            f"docs/research/arg-image-budgets-{name}-2026-12-22.csv"
        ).read_bytes()


def test_chi_coverage_replay():
    def read(name):
        with Path(f"docs/research/arg-chi-{name}-2026-12-22.csv").open() as stream:
            return list(csv.DictReader(stream))

    poses = read("poses")
    assert len(poses) == 263
    winners = {r["source_sha"]: r for r in read("winners") if r["budget"] == "10"}
    for expected in read("coverage"):
        d = expected["source_sha"]
        rows = [r for r in poses if r["source_sha"] == d]
        winner = winners.pop(d)
        for r in rows:
            r["winner"] = int(r["winner"])
            assert r["winner"] == (r["staged_sha"] == winner["staged_sha"])
            r["sym"] = float(r["sym"])
            for i in range(1, 5):
                r[f"through{i}"] = int(
                    max(float(r[f"error{j}_deg"]) for j in range(1, i + 1)) <= 40
                )
        assert {k: str(v) for k, v in arg_chi_coverage.coverage(rows).items()} == expected
    assert not winners
