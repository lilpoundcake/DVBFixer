import os
import signal
import subprocess
import sys
from pathlib import Path

import pytest

from dvbfixer.batch import extract_batch_options, run_directory
from dvbfixer.batch_workers import _cpu_limit, _pool

ATOM = "ATOM      1  CA  HIE A   1       0.000   0.000   0.000  1.00  0.00           C\n"


@pytest.fixture
def paths(tmp_path):
    source = tmp_path / "input"
    source.mkdir()
    (source / "β.ent").write_text(ATOM)
    (source / "a.pdb").write_text(ATOM)
    return source, tmp_path / "out"


def _args(source, output, workers=2):
    return ["--input-dir", str(source), "--output-dir", str(output),
            "--batch-workers", str(workers)]


@pytest.mark.parametrize("code", [130, 143])
@pytest.mark.parametrize("backend", [[], ["--backend=diffusion"]])
@pytest.mark.parametrize("fail_fast", [False, True])
def test_model_cancellation_stops_before_second_file(paths, code, backend, fail_fast):
    options, _ = extract_batch_options(_args(*paths, 1))
    options.fail_fast = fail_fast
    seen = []

    def cancelled(argv):
        seen.append(Path(argv[0]).name)
        raise SystemExit(code)

    with pytest.raises(SystemExit) as error:
        run_directory("model", cancelled, options, backend)
    assert error.value.code == code
    assert seen == ["a.pdb"]


@pytest.mark.skipif(os.name != "posix", reason="POSIX workers")
@pytest.mark.parametrize("command", ["rename", "puppet"])
def test_real_cli_ordered_tee_and_serial_equivalence(paths, tmp_path, command):
    source, output = paths
    serial = tmp_path / "serial"
    env = dict(os.environ, PYTHONPATH=str(Path(__file__).resolve().parents[1] / "src"))
    if _cpu_limit() < 2:
        pytest.skip("needs two CPUs")
    for destination, workers in [(serial, 1), (output, 2)]:
        log = tmp_path / f"{workers}.log"
        subprocess.run(
            [sys.executable, "-m", "dvbfixer.cli", command,
             *_args(source, destination, workers), "--log-file", str(log)],
            capture_output=True, check=True, timeout=20, env=env,
        )
        text = log.read_text()
        assert text.index("[1/2] a.pdb") < text.index("[2/2] β.ent")
        assert "2 succeeded, 0 failed" in text
        if command == "rename":
            assert f"Wrote {destination / 'a_canon.pdb'}" in text
    assert {p.name: p.read_bytes() for p in serial.iterdir()} == {
        p.name: p.read_bytes() for p in output.iterdir()
    }


@pytest.fixture
def two_cpus(monkeypatch):
    monkeypatch.setattr("dvbfixer.batch_workers._cpu_limit", lambda: 2)


@pytest.mark.skipif(os.name != "posix", reason="POSIX workers")
def test_per_file_failure_never_publishes_partial_file(paths, two_cpus, capsys):
    source, output = paths
    (source / "a.pdb").write_text(ATOM + "ATOM\n")
    options, _ = extract_batch_options(_args(*paths))
    with pytest.raises(SystemExit) as error:
        run_directory("puppet", pytest.fail, options, [])
    assert error.value.code == 1
    assert [p.name for p in output.iterdir()] == ["β_puppet.pdb"]
    text = capsys.readouterr().out
    assert "1 succeeded, 1 failed, 0 not processed" in text
    assert "Cause: IndexError" in text


@pytest.mark.skipif(os.name != "posix", reason="POSIX workers")
@pytest.mark.parametrize("case", ["collision", "link", "cif", "nested", "existing",
                                   "log", "flags", "model", "workers", "fail-fast", "recursive"])
def test_reject_unsafe_parallel_inputs(paths, case, two_cpus):
    source, output = paths
    args = _args(source, output, 3 if case == "workers" else 2)
    if case == "collision":
        (source / "a.ent").write_text(ATOM)
    elif case == "link":
        (source / "b.ent").symlink_to(source / "a.pdb")
    elif case == "cif":
        (source / "b.cif").touch()
    elif case == "nested":
        args = _args(source, source / "output")
    elif case == "existing":
        output.mkdir()
    elif case == "log":
        args.extend(["--log-file", str(source / "a.pdb")])
    elif case in {"fail-fast", "recursive"}:
        args.append(f"--{case}")
    with pytest.raises(SystemExit) as error:
        options, _ = extract_batch_options(args)
        run_directory("model" if case == "model" else "rename", pytest.fail,
                      options, ["-ofoo"] if case == "flags" else [])
    assert error.value.code != 1
    assert not output.exists() or not list(output.iterdir())
    assert not (source / "output").exists()
    assert (source / "a.pdb").read_text() == ATOM


@pytest.mark.skipif(os.name != "posix", reason="POSIX workers")
@pytest.mark.parametrize("sig", [signal.SIGINT, signal.SIGTERM])
def test_interrupt_reaps_every_worker_and_restores_handler(sig):
    previous = signal.getsignal(sig)
    with pytest.raises(SystemExit) as error, _pool("rename", 2) as workers:
        signal.raise_signal(sig)
    assert error.value.code == 128 + sig
    assert signal.getsignal(sig) == previous
    assert all(worker.returncode is not None for worker in workers)


@pytest.mark.skipif(os.name != "posix", reason="POSIX workers")
def test_concurrent_destination_creation_is_never_overwritten(paths, two_cpus, monkeypatch):
    _, output = paths
    options, _ = extract_batch_options(_args(*paths))
    link = os.link

    def race(staged, destination):
        destination.write_text("external")
        link(staged, destination)

    monkeypatch.setattr(os, "link", race)
    with pytest.raises(FileExistsError):
        run_directory("rename", pytest.fail, options, [])
    assert list(output.iterdir()) == [output / "a_canon.pdb"]
    assert (output / "a_canon.pdb").read_text() == "external"


def test_batch_worker_parser_requires_input_and_bounds():
    options, _ = extract_batch_options([])
    assert options.batch_workers == 1
    for args in (["--batch-workers=2"], ["--input-dir=x", "--batch-workers=5"],
                 ["--input-dir=x", "--batch-workers=0"]):
        with pytest.raises(SystemExit) as error:
            extract_batch_options(args)
        assert error.value.code == 2
