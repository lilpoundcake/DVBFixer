import json

import pytest
from scripts.exposure_audit import local, paired, reference


def test_mutual_comparison_excludes_failures_and_tracks_direction():
    rows = [
        dict(case="a", source_sha="a", method="old", pdb_sha="one", failed="", sym_rmsd="1.5"),
        dict(case="a", source_sha="a", method="new", pdb_sha="two", failed="", sym_rmsd="1"),
        dict(case="b", source_sha="b", method="old", pdb_sha="x", failed="geometry"),
        dict(case="b", source_sha="b", method="new", pdb_sha="y", failed="", sym_rmsd="2"),
    ]
    result = paired(rows, "old", "new", "failed")
    assert result["mutual"] == result["wins"] == 1
    assert result["deltas"] == {"a": -0.5}
    with pytest.raises(ValueError, match="different masks"):
        paired(rows[:-1], "old", "new", "failed")
    rows[1]["pdb_sha"] = ""
    assert paired(rows, "old", "new", "failed")["mean"] is None


def test_observed_site_only_and_exact_mask(tmp_path):
    def atom(i, n, chain):
        return (
            f"ATOM  {i:5} {n:^4} ARG {chain}  11B      1.000   2.000   3.000  1.00 10.00          {n[0]:>2}\n"
        ).encode()

    parent = tmp_path / "parent.pdb"
    masked = tmp_path / "input.pdb"
    preflight = tmp_path / "preflight.json"
    preflight.write_text('{"completed_background":{}}')
    kept = atom(1, "CB", "a") + atom(2, "CG", "A")
    parent.write_bytes(
        b"REMARK 500 EXAMPLE\n"
        + kept
        + b"".join(atom(i, n, "a") for i, n in enumerate(local.NAMES, 3))
    )
    masked.write_bytes(kept)
    target = dict(site=["a", "11", "B"], res="ARG", names=local.NAMES)
    case = dict(
        targets=[target],
        flags=[],
        parent=parent,
        input=masked,
        parent_sha=local.sha(parent.read_bytes()),
        source_sha=local.sha(kept),
    )
    assert set(reference(case)) == set(local.NAMES)
    masked.write_bytes(atom(1, "CB", "a"))
    with pytest.raises(ValueError, match="mask drift"):
        reference(dict(case, source_sha=local.sha(masked.read_bytes())))
    preflight.write_text(json.dumps({"completed_background": {str(tuple(target["site"])): ["CG"]}}))
    with pytest.raises(ValueError, match="generated reference"):
        reference(case)
