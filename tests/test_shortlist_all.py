"""Synthetic controls for frozen shortlist fan-out and compact readback."""

import pytest
from scripts.shortlist_all import check_protocol, compact, positions


def fixture(extra=()):
    fits = [
        dict(
            fit=dict(
                index=str(i),
                issues=["images"] if i == 1 else [],
                output_sha=str(i),
                candidate={"x": i},
            )
        )
        for i in range(18)
    ]
    rows = [
        dict(
            index=str(i), arm=arm, position=p, issues="images" if i == 1 else "", staged_sha=str(i)
        )
        for arm, ids in (("rescue", [0, 1, *extra]), ("fifteen", range(15)))
        for p, i in enumerate(ids, 1)
    ]
    return dict(label="mask", source_sha="d"), rows, fits


@pytest.mark.parametrize("extra", [(), (16,), (16, 15)])
def test_union_keeps_fifteen_order_and_refusals(extra):
    poses, attempts = positions(*fixture(extra))
    assert [a["attempted"] for a in attempts] == list(map(str, [*range(15), *extra]))
    assert attempts[0]["index"] == "0"
    assert attempts[1]["index"] == "" and attempts[1]["issues"] == "images"
    assert "1" not in poses and len(poses) == 14 + len(extra)


def test_reject_fit_drift_and_overflow():
    case, rows, fits = fixture()
    rows[0]["staged_sha"] = "other"
    with pytest.raises(ValueError, match="fit drift"):
        positions(case, rows, fits)
    with pytest.raises(ValueError, match="coverage"):
        positions(*fixture((15, 16, 17)))


def test_compact_preserves_unpublished_and_requires_empty_padding():
    _, attempts = positions(*fixture())
    attempts = attempts[:2] + [dict(attempts[0], source_sha="e")]
    rows = [
        dict(
            a,
            staged_sha=a["output_sha"] if a["index"] else "",
            pdb_sha="",
            failed="unpublished" if a["index"] else "no proposal",
        )
        for a in attempts
    ]
    grid = {"d": {}, "e": {}}
    with pytest.raises(ValueError, match="incomplete"):
        compact(grid, attempts, rows)
    rows.append(dict(rows[1], source_sha="e"))
    assert compact(grid, attempts, rows) == [rows[0], rows[2]]
    with pytest.raises(ValueError, match="unexpected"):
        compact(grid, attempts, rows + rows[:1])
    rows[-1]["index"] = "1"
    with pytest.raises(ValueError, match="padding"):
        compact(grid, attempts, rows)


def test_protocol_allows_relocated_archive_only():
    a = dict(case="mask", index="0")
    cmd = [
        "dvbfixer",
        "prepare",
        "/old/mask/0/input.pdb",
        "-o",
        "/old/mask/0/shared-heavy/prepared.pdb",
        "--heavy-backend",
        "chemical-reconstruction",
        "--atom-naming",
        "standard",
        "--keep-water",
    ]
    check_protocol(dict(command=cmd), a)
    for changed in [cmd[:-1], cmd + ["--no-propka"], [*cmd[:2], "/other/input.pdb", *cmd[3:]]]:
        with pytest.raises(ValueError, match="protocol"):
            check_protocol(dict(command=changed), a)
