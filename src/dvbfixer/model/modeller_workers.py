"""Local execution of MODELLER ModelTask and LoopTask batches.

Spawn a clean interpreter per candidate, with only private parent/child pipes.
The parent remains responsible for restraints, stage barriers and ranking.
"""

from __future__ import annotations

import multiprocessing
import signal
import threading
from contextlib import contextmanager
from multiprocessing.connection import wait

from dvbfixer.timings import stage


def _run_candidate(task, sender):
    with sender:
        try:
            if hasattr(task, "verbose"):
                from modeller import log

                log.verbose() if task.verbose else log.none()
            # MODELLER 10.8's Task._do_run invokes this exact call. These
            # two task types use a shared working directory, no file transfers.
            result = task.run(*task._args, **task._vars)
            sender.send((True, result))
        except Exception as exc:
            sender.send((False, f"{type(exc).__name__}: {exc}"))


class LocalModellerJob:
    """MODELLER's queue_task/run_all_tasks interface, preserving submission order."""

    def __init__(self, workers, verbose=None):
        if not 2 <= workers <= 8:
            raise ValueError("parallel MODELLER requires 2 to 8 workers")
        self.workers = workers
        self.verbose = verbose
        self.pending = []

    def queue_task(self, task):
        if task.input_files or task.output_files or task.run_in_tempdir:
            raise RuntimeError("unsupported MODELLER task file transfer")
        if self.verbose is not None:
            task.verbose = self.verbose
        self.pending.append(task)

    def run_all_tasks(self):
        tasks, self.pending = self.pending, []
        if not tasks:
            return []
        label = "loops" if hasattr(tasks[0], "id1") else "initial"
        count = min(self.workers, len(tasks))
        noun = "candidate" if len(tasks) == 1 else "candidates"
        slots = "worker" if count == 1 else "workers"
        print(f"MODELLER {label}: {len(tasks)} {noun}, up to {count} local {slots}", flush=True)
        with stage(f"modeller.parallel_{label}"):
            if threading.current_thread() is not threading.main_thread():
                return _run_batch(tasks, count)
            previous = signal.getsignal(signal.SIGTERM)
            try:
                signal.signal(signal.SIGTERM, _cancel)
                return _run_batch(tasks, count)
            finally:
                signal.signal(signal.SIGTERM, previous)


def _cancel(signum, frame):
    raise SystemExit(128 + signum)


@contextmanager
def _registering_worker():
    """Deliver cancellation only after the new child is reachable by cleanup.

    Blocking signals with pthread_sigmask would also block them in the child.
    """
    if threading.current_thread() is not threading.main_thread():
        yield
        return
    pending = []

    def defer(signum, frame):
        pending.append(signum)

    handlers = {}
    try:
        for sig in (signal.SIGTERM, signal.SIGINT):
            if signal.getsignal(sig) in (_cancel, signal.default_int_handler):
                handlers[sig] = signal.signal(sig, defer)
        yield
    finally:
        for sig, previous in handlers.items():
            signal.signal(sig, previous)
        if pending:
            handlers[pending[0]](pending[0], None)


def _run_batch(tasks, limit):
    ctx = multiprocessing.get_context("spawn")
    results = [None] * len(tasks)
    active = {}
    next_index = 0
    try:
        while next_index < len(tasks) or active:
            while next_index < len(tasks) and len(active) < limit:
                reader, writer = ctx.Pipe(duplex=False)
                process = ctx.Process(target=_run_candidate, args=(tasks[next_index], writer))
                try:
                    with _registering_worker():
                        process.start()
                        active[reader] = (next_index, process)
                except BaseException:
                    reader.close()
                    raise
                finally:
                    writer.close()
                next_index += 1
            for reader in wait(active):
                index, process = active[reader]
                try:
                    ok, value = reader.recv()
                except EOFError as exc:
                    raise RuntimeError(f"MODELLER worker exited during {tasks[index]}") from exc
                if not ok:
                    raise RuntimeError(f"MODELLER worker failed during {tasks[index]}: {value}")
                process.join()
                if process.exitcode:
                    raise RuntimeError(f"MODELLER worker exited with code {process.exitcode}")
                results[index] = value
                del active[reader]
                reader.close()
                process.close()
    finally:
        for reader, (_, process) in active.items():
            reader.close()
            if process.is_alive():
                process.terminate()
        for _, process in active.values():
            process.join(timeout=2)
            if process.is_alive():
                process.kill()
                process.join()
            process.close()
    return results


def configure_workers(model, workers, models, loops):
    if workers == 1 or max(models, loops) <= 1:
        return
    import modeller

    if getattr(modeller, "__version__", None) != "10.8":
        raise RuntimeError("Parallel MODELLER tasks require MODELLER 10.8; use --modeller-workers 1")
    print("MODELLER parallel sampling uses a different random stream; "
          "scores and selected coordinates can differ from serial runs.", flush=True)
    model.use_parallel_job(LocalModellerJob(workers, bool(modeller.log.output)))
