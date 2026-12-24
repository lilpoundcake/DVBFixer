"""Real CLI parity and cancellation at the diagnose worker boundary."""

import json
import os
import signal
import subprocess
import sys
from pathlib import Path

import pytest

from dvbfixer.batch import extract_batch_options, run_directory
from dvbfixer.batch_workers import _cpu_limit

ROOT = Path(__file__).resolve().parents[1]
UBQ = ROOT / "tests/fixtures/protein_context/1UBQ.pdb"
pytestmark = pytest.mark.skipif(os.name != "posix", reason="POSIX workers")


@pytest.fixture
def inputs(tmp_path):
    if _cpu_limit() < 2:
        pytest.skip("needs two CPUs")
    source = tmp_path / "input"
    source.mkdir()
    lines = UBQ.read_text().splitlines(keepends=True)
    (source / "a.pdb").write_bytes(UBQ.read_bytes())
    # One deliberately coincident atom; the report must survive exit 1.
    atoms = [i for i, line in enumerate(lines) if line.startswith("ATOM  ")]
    row = lines[atoms[14]]
    lines[atoms[14]] = row[:30] + lines[atoms[0]][30:54] + row[54:]
    (source / "β.ent").write_text("".join(lines))
    (source / "γ.pdb").write_bytes(UBQ.read_bytes())
    return source


def _env():
    return dict(os.environ, PYTHONPATH=str(ROOT / "src"))


@pytest.mark.parametrize("bad,stop", [(False, False), (False, True), (True, False), (True, True)])
def test_serial_parity(inputs, bad, stop):
    if bad:
        (inputs / "b.pdb").write_text("ATOM      X\n")
    original = {p.name: p.read_bytes() for p in inputs.iterdir()}
    snapshots = []
    for workers in (1, 2):
        destination = f"reports{workers}"
        log = inputs.parent / f"{workers}.log"
        result = subprocess.run(
            [sys.executable, "-m", "dvbfixer.cli", "diagnose", "--input-dir", "input",
             "--output-dir", destination, "--batch-workers", str(workers),
             "--log-file", str(log), "--only", "structural", "--verbose",
             *(["--fail-fast"] if stop else []), *([] if bad else ["--format=json"])],
            cwd=inputs.parent, env=_env(), capture_output=True, timeout=30,
        )
        assert result.returncode == 1, result.stderr
        reports = {p.name: p.read_bytes() for p in (inputs.parent / destination).iterdir()}
        text = log.read_text()
        if bad:
            assert "Failed to load input/b.pdb" in text
            assert "1 failed" in text
            assert "b_diagnose.txt" not in reports
        else:
            assert "1 with ERROR findings, 0 execution failures" in text
            assert f"report: {destination}/β_diagnose.json" in text
            assert json.loads(reports["β_diagnose.json"])["input"] == "input/β.ent"
        skipped = (2 if bad else 1) if stop else 0
        assert f"{skipped} not processed." in text
        assert len(reports) == 3 - skipped
        assert ("γ.pdb" in text) == (not stop)
        snapshots.append(reports)
    assert snapshots[0] == snapshots[1]
    assert {p.name: p.read_bytes() for p in inputs.iterdir()} == original


@pytest.mark.parametrize("flag", ["-oother", "--output=other", "--out=other", "--", "extra.pdb"])
def test_refuse_destination_override(tmp_path, flag):
    source = tmp_path / "input"
    source.mkdir()
    output = tmp_path / "reports"
    options, _ = extract_batch_options(
        ["--input-dir", str(source), "--output-dir", str(output), "--batch-workers=2"]
    )
    with pytest.raises(SystemExit):
        run_directory("diagnose", pytest.fail, options, [flag])
    assert not output.exists()


def test_sigterm_kills_native_child_and_discards_staging(inputs):
    import fcntl

    root = inputs.parent
    probe = root / "probe"
    probe.write_text(
        "#!/usr/bin/env python\n"
        "import fcntl, os, signal, time\n"
        "env = os.environ\n"
        "marker = open(env['MARKER'] + '.' + str(os.getpid()), 'w')\n"
        "fcntl.flock(marker, fcntl.LOCK_EX)\n"
        "print(env['OMP_NUM_THREADS'], env['OPENBLAS_NUM_THREADS'], env['TMPDIR'], "
        "file=marker, flush=True)\n"
        "os.kill(int(env['CLI_PID']), signal.SIGTERM)\n"
        "time.sleep(15)\n"
    )
    probe.chmod(0o700)
    env = _env()
    env.update(PATH=f"{root}:{env['PATH']}", MARKER=str(root / "seen"),
               OMP_NUM_THREADS="6", OPENBLAS_NUM_THREADS="6")
    result = subprocess.run(
        [sys.executable, "-c",
         "import os; os.environ['CLI_PID']=str(os.getpid()); from dvbfixer.cli import main; main()",
         "diagnose", "--input-dir", "input", "--output-dir", "reports",
         "--only", "steric", "--batch-workers=2", "--log-file", "run.log"],
        cwd=root, env=env, capture_output=True, timeout=12,
    )
    assert result.returncode == 128 + signal.SIGTERM, result.stderr
    markers = list(root.glob("seen.*"))
    assert markers
    for marker in markers:
        # A dead grandchild may briefly remain a zombie; its lock must be gone.
        with marker.open() as stream:
            fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
            line = stream.read()
        if not line:
            continue  # second worker interrupted before writing its marker
        omp, blas, scratch = line.strip().split(" ", 2)
        assert omp == blas == "1"
        assert Path(scratch).is_relative_to((root / "reports").resolve())
    assert not list((root / "reports").iterdir())
