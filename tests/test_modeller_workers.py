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
    with pytest.raises(SystemExit):
        parser(["input", backend, "diffusion", "--modeller-workers=2"])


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
    from openmm.app import PDBFile

    from dvbfixer.ffutils.geometry import find_d_residues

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
         "--num-loops", "2", "--modeller-workers", "2", "--num-output", "4",
         "--log-file", "model.log", "--timings", "-o", "result.pdb"],
        cwd=tmp_path, env=dict(os.environ, PYTHONPATH=os.pathsep.join(
            os.path.abspath(p) for p in sys.path
        )), check=True, timeout=120,
    )
    log = (tmp_path / "model.log").read_text()
    assert "modeller.parallel_initial" in log and "modeller.parallel_loops" in log
    for rank in range(1, 5):
        pdb = PDBFile(str(tmp_path / f"result_{rank}.pdb"))
        assert not find_d_residues(pdb.topology, pdb.positions)
        assert (tmp_path / f"result_{rank}.dat").stat().st_size
