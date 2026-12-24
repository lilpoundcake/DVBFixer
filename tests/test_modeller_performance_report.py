"""Reproduce the performance gate without a licensed model run."""

import hashlib
import json
from pathlib import Path

import pytest
from scripts.check_modeller_performance import analyze, held_out_rmsd


def test_held_out_coordinates_never_enter_fit(tmp_path):
    source = Path(__file__).parent / "fixtures/protein_context/1UBQ.pdb"
    moved = tmp_path / "moved.pdb"
    lines = []
    for line in source.read_text().splitlines(True):
        if line.startswith("ATOM  ") and line[21] == "A" and 10 <= int(line[22:26]) <= 13:
            line = f"{line[:30]}{float(line[30:38]) + 3:8.3f}{line[38:]}"
        lines.append(line)
    moved.write_text("".join(lines))
    assert held_out_rmsd(source, moved) == pytest.approx(3, abs=1e-5)


def test_performance_gate_and_retained_output_integrity(tmp_path):
    records = []
    for arm, duration in (("baseline", 10), ("serial", 11), ("parallel", 14)):
        folder = tmp_path / f"1FR2-{arm}-0"
        folder.mkdir()
        hashes = {}
        for rank in range(1, 5):
            for ext in ("pdb", "dat"):
                name = f"result_{rank}.{ext}"
                (folder / name).write_bytes(b"fixture")
                hashes[name] = hashlib.sha256(b"fixture").hexdigest()
        records.append(dict(case="1FR2", arm=arm, repeat=0, source_sha256="same",
                            hashes=hashes, wall_s=duration, peak_tree_rss_mib=100,
                            diagnostics=[{"summary": {"ERROR": 0}} for _ in range(4)]))
    records[-1]["diagnostics"][-1]["summary"]["ERROR"] = 6
    (tmp_path / "summary.json").write_text(json.dumps({
        "runs": records, "revisions": {}, "failures": [],
    }))
    assert analyze(tmp_path, 1.10)["failures"] == []
    assert analyze(tmp_path, check_all_ranks=True)["failures"] == [
        "1FR2-parallel rank 4: 6 diagnostic errors",
    ]
    assert "serial time ratio" in analyze(tmp_path, 1.05)["failures"][0]
    (tmp_path / "1FR2-serial-0/result_3.dat").write_bytes(b"changed")
    with pytest.raises(ValueError, match="changed output"):
        analyze(tmp_path)
