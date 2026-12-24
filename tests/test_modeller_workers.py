"""Local worker orchestration, independent of the licensed MODELLER runtime."""

import multiprocessing
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

import pytest

from dvbfixer import homology, zbs
from dvbfixer.model import cli
from dvbfixer.model.modeller_workers import LocalModellerJob, configure_workers


@pytest.mark.parametrize(("parser", "backend"), [
    (cli.parse_args, "--backend"), (homology.parse_args, "--backend"),
    (zbs.parse_args, "--model-backend"),
])
def test_workers_cli(parser, backend):
    assert parser(["input"]).modeller_workers == 1
    assert parser(["input", "--modeller-workers=8"]).modeller_workers == 8
    for bad in ("0", "9", "2.5"):
        with pytest.raises(SystemExit):
            parser(["input", "--modeller-workers", bad])
    for option in ("--modeller-workers=2", "--modeller-w=2", "-n2", "-vn2"):
        with pytest.raises(SystemExit):
            parser(["input", backend, "diffusion", option])


def test_unsupported_version_only_blocks_parallel(monkeypatch):
    monkeypatch.setitem(sys.modules, "modeller", object())
    configure_workers(object(), 1, 2, 2)
    with pytest.raises(RuntimeError, match="10.8"):
        configure_workers(object(), 2, 2, 2)


class _Task:
    input_files = output_files = ()
    run_in_tempdir = False
    _vars = {}

    def __init__(self, value):
        self._args = (value,)

    def run(self, value):
        if value == "error":
            raise ValueError("broken model")
        if value == "exit":
            os._exit(2)
        time.sleep(value)
        return value, os.getpid()


def test_order_and_stage_barrier():
    configure_workers(object(), 1, 5, 5)
    configure_workers(object(), 8, 1, 1)
    job = LocalModellerJob(2)
    for value in (0.25, 0, 0.01):
        job.queue_task(_Task(value))
    results = job.run_all_tasks()
    assert [v for v, _ in results] == [0.25, 0, 0.01]
    assert all(pid != os.getpid() for _, pid in results)
    assert job.run_all_tasks() == []


@pytest.mark.parametrize("failure", ["error", "exit"])
def test_worker_failure_reaps_siblings(failure):
    job = LocalModellerJob(2)
    children = set(multiprocessing.active_children())
    job.queue_task(_Task(20))
    job.queue_task(_Task(failure))
    with pytest.raises(RuntimeError, match="broken model|worker exited"):
        job.run_all_tasks()
    assert set(multiprocessing.active_children()) <= children


@pytest.mark.skipif(os.name != "posix", reason="POSIX cancellation")
@pytest.mark.parametrize("sig", [signal.SIGTERM, signal.SIGINT])
def test_signal_during_start_reaps_new_child(monkeypatch, sig):
    cls = multiprocessing.get_context("spawn").Process
    start = cls.start
    children = set(multiprocessing.active_children())

    def interrupt(process):
        start(process)
        signal.raise_signal(sig)

    monkeypatch.setattr(cls, "start", interrupt)
    job = LocalModellerJob(2)
    job.queue_task(_Task(20))
    with pytest.raises(SystemExit if sig == signal.SIGTERM else KeyboardInterrupt):
        job.run_all_tasks()
    assert set(multiprocessing.active_children()) <= children


@pytest.mark.skipif(os.name != "posix", reason="POSIX cancellation")
def test_cancel_reaps_workers_and_restores_handler(monkeypatch):
    def cancel(active):
        assert len(active) == 2
        assert signal.getsignal(signal.SIGTERM) is not previous
        signal.raise_signal(signal.SIGTERM)

    monkeypatch.setattr("dvbfixer.model.modeller_workers.wait", cancel)
    previous = signal.getsignal(signal.SIGTERM)
    children = set(multiprocessing.active_children())
    job = LocalModellerJob(2)
    job.queue_task(_Task(20))
    job.queue_task(_Task(20))
    with pytest.raises(SystemExit) as exc:
        job.run_all_tasks()
    assert exc.value.code == 128 + signal.SIGTERM
    assert signal.getsignal(signal.SIGTERM) == previous
    assert set(multiprocessing.active_children()) <= children


@pytest.mark.slow
def test_parallel_model_cli_drains_log_and_ranks_all_outputs(tmp_path):
    baseline = _parallel_outputs(tmp_path / "per_model", 2)
    grouped = _parallel_outputs(tmp_path / "grouped", 3)
    assert grouped == baseline


def _parallel_outputs(tmp_path, workers):
    from openmm.app import PDBFile

    from dvbfixer.ffutils.geometry import find_d_residues

    tmp_path.mkdir()
    root = Path(__file__).resolve().parents[1]
    source = root / "tests/fixtures/protein_context/1UBQ.pdb"
    gapped = tmp_path / "input.pdb"
    gapped.write_text("".join(
        line for line in source.read_text().splitlines(True)
        if line.startswith(("SEQRES", "ATOM  ", "TER "))
        and not (line.startswith("ATOM  ") and line[21] == "A" and 10 <= int(line[22:26]) <= 13)
    ) + "END\n")
    subprocess.run(
        [sys.executable, "-m", "dvbfixer.cli", "model", str(gapped), "-n", "2",
         "--num-loops", "2", "--modeller-workers", str(workers), "--num-output", "4",
         "--log-file", "model.log", "--timings", "--keep-workdir", "-o", "result.pdb"],
        cwd=tmp_path, env=dict(os.environ, TMPDIR=str(tmp_path), PYTHONPATH=os.pathsep.join(
            os.path.abspath(p) for p in sys.path
        )), check=True, timeout=120,
    )
    log = (tmp_path / "model.log").read_text()
    assert "modeller.parallel_initial" in log and "modeller.parallel_loops" in log
    if workers == 3:
        assert "MODELLER loops: 3 candidates" in log
        assert "MODELLER loops: 1 candidate," in log
    workdir, = tmp_path.glob("dvbfixer_model_*")

    def coordinates(path):
        return {line[12:27]: line[30:54] for line in path.read_text().splitlines()
                if line.startswith("ATOM  ")}

    loops = list(workdir.glob("target.BL*.pdb"))
    assert len(loops) == 4
    for loop in loops:
        initial = coordinates(workdir / f"target.B9999{loop.stem[-4:]}.pdb")
        refined = coordinates(loop)
        assert refined.keys() == initial.keys()
        moved = {int(key[-5:]) for key, xyz in refined.items() if xyz != initial[key]}
        assert moved == {10, 11, 12, 13}
    assert len({tuple(coordinates(path).items()) for path in loops}) == 4
    scores = [float(line.split("molpdf=")[1].split(")")[0])
              for line in log.splitlines() if line.startswith("Wrote ") and "molpdf=" in line]
    assert len(scores) == 4 and scores == sorted(scores)
    for rank in range(1, 5):
        pdb = PDBFile(str(tmp_path / f"result_{rank}.pdb"))
        assert not find_d_residues(pdb.topology, pdb.positions)
        assert (tmp_path / f"result_{rank}.dat").stat().st_size
    return (
        {p.name: p.read_bytes() for p in tmp_path.glob("result_*.*")},
        {p.name: coordinates(p) for p in loops},
        scores,
    )
