"""Bounded POSIX workers for audited single-output PDB commands."""

from __future__ import annotations

import argparse
import io
import json
import os
import signal
import subprocess
import sys
from collections.abc import Iterator
from contextlib import contextmanager, redirect_stderr, redirect_stdout, suppress
from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import current_thread, main_thread

from dvbfixer.command_registry import get_command


def _inside(directory: Path, source: Path) -> bool:
    # Compare identities as well as spelling on case-insensitive volumes.
    return any(parent.samefile(source) for parent in (directory, *directory.parents))


def validate_paths(options: argparse.Namespace) -> tuple[Path, Path]:
    if options.recursive:
        raise SystemExit("Use --batch-workers 1 with --recursive")
    if not options.output_dir:
        raise SystemExit("Parallel batch requires an explicit new --output-dir")
    source = Path(options.input_dir).expanduser().resolve()
    output = Path(options.output_dir).expanduser()
    if not source.is_dir():
        raise SystemExit(f"Input directory does not exist: {source}")
    if (not output.parent.is_dir() or output.is_symlink() or output.exists()
            or _inside(output.parent.resolve(), source)):
        raise SystemExit("Parallel batch requires a new output directory outside input "
                         "with an existing parent")
    for path in (
        Path(options.log_file).expanduser() if options.log_file else None,
        Path(options.timings_json) if options.timings_json else None,
    ):
        if path is None:
            continue
        if (not path.parent.is_dir() or _inside(path.parent.resolve(), source)
                or path.is_symlink() or path.resolve() == output.resolve()
                or (path.exists() and (not path.is_file() or path.stat().st_nlink != 1))):
            raise SystemExit("Parallel logs/timings require separate regular files outside "
                             "input and output with existing parents")
    # Report the same input spelling (including relative paths) as serial.
    return Path(options.input_dir).expanduser(), output


def _worker(command: str) -> None:
    from dvbfixer.batch import _last_reported_error

    # Keep native library output out of the JSON protocol and in the CLI tee.
    protocol = os.fdopen(os.dup(1), "w", encoding="ascii")
    os.dup2(2, 1)
    main = import_module(get_command(command).module).main
    for line in sys.stdin:
        source, target, argv = json.loads(line)
        out, err = io.StringIO(), io.StringIO()
        reason = None
        findings = False
        try:
            with redirect_stdout(out), redirect_stderr(err):
                main([source, *argv, "-o", target])
        except SystemExit as exc:
            if exc.code in (130, 143):
                raise
            if command == "diagnose" and exc.code == 1:
                findings = True
            elif exc.code:
                reason = _last_reported_error(out.getvalue() + "\n" + err.getvalue()) or (
                    f"command exited with status {exc.code}"
                    if isinstance(exc.code, int) else str(exc.code)
                )
        except Exception as exc:
            reason = f"{type(exc).__name__}: {exc}"
        if command == "diagnose" and reason is None and not Path(target).stat().st_size:
            reason = "diagnose returned without a report"
        print(json.dumps([out.getvalue(), err.getvalue(), reason, findings]),
              file=protocol, flush=True)


def _cpu_limit() -> int:
    limits = [4, os.cpu_count() or 1]
    if hasattr(os, "sched_getaffinity"):
        limits.append(len(os.sched_getaffinity(0)))
    if "SLURM_CPUS_PER_TASK" in os.environ:
        value = os.environ["SLURM_CPUS_PER_TASK"]
        limits.append(int(value) if value.isdecimal() else 1)
    if sys.platform == "linux":
        try:
            quota, period = Path("/sys/fs/cgroup/cpu.max").read_text().split()
            if quota != "max":
                limits.append(int(quota) // int(period))
        except FileNotFoundError:
            pass
        except (OSError, ValueError, ZeroDivisionError):
            return 1
    return min(limits)


class _FailFast(Exception):
    """Discard speculative work without draining unconsumed worker pipes."""


@contextmanager
def _pool(
    command: str, count: int, scratch: str | None = None,
) -> Iterator[list[subprocess.Popen[str]]]:
    # No fork of the live tee threads, multiprocessing resource tracker, or
    # unbounded task queue. Defer interrupts across spawn/registration and reap.
    children: list[subprocess.Popen[str]] = []
    busy = True
    pending = None

    def cancel(signum, frame):
        nonlocal pending
        pending = 128 + signum
        if not busy:
            raise SystemExit(pending)

    previous = {sig: signal.signal(sig, cancel) for sig in (signal.SIGINT, signal.SIGTERM)}
    try:
        env = os.environ.copy()
        if command == "diagnose":
            for name in ("OMP_NUM_THREADS", "OMP_THREAD_LIMIT", "OPENBLAS_NUM_THREADS",
                         "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                         "NUMEXPR_NUM_THREADS", "OPENMM_CPU_THREADS"):
                env[name] = "1"
        for index in range(count):
            if scratch:
                private = Path(scratch).resolve() / f"worker-{index}"
                private.mkdir(mode=0o700)
                env["TMPDIR"] = str(private)
            children.append(subprocess.Popen(
                [sys.executable, "-I", "-c",
                 "import sys; sys.path.insert(0,sys.argv[1]); "
                 "from dvbfixer.batch_workers import _worker; _worker(sys.argv[2])",
                 str(Path(__file__).resolve().parents[1]), command],
                stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, encoding="ascii",
                start_new_session=True, env=env,
            ))
            if pending:
                raise SystemExit(pending)
        busy = False
        if pending:
            raise SystemExit(pending)
        yield children
        for child in children:
            assert child.stdin is not None
            child.stdin.close()
        for child in children:
            if child.wait():
                raise SystemExit(f"Batch worker exited unexpectedly ({child.returncode})")
    except _FailFast:
        pass
    finally:
        busy = True
        try:
            for child in children:
                if child.returncode == 0:
                    continue
                # Probe may still be alive even if its direct parent exited.
                with suppress(ProcessLookupError):
                    os.killpg(child.pid, signal.SIGKILL)
            for child in children:
                child.wait()
                if child.stdin is not None:
                    child.stdin.close()
                if child.stdout is not None:
                    child.stdout.close()
        finally:
            for sig, handler in previous.items():
                signal.signal(sig, handler)
    if pending:
        raise SystemExit(pending)


def run_parallel(
    command: str, suffix: str, options: argparse.Namespace, argv: list[str],
) -> tuple[int, int, list[tuple[Path, str]], list[tuple[Path, Path]]]:
    if os.name != "posix" or command not in {"rename", "puppet", "diagnose"}:
        raise SystemExit("Parallel batch supports only POSIX rename/puppet/diagnose")
    if command == "diagnose":
        from dvbfixer.diagnose.cli import parse_args

        allowed = {"--only", "--severity", "--include-water", "--clash-mode",
                   "--clash-cutoff", "--probe-radii", "--scope-residue",
                   "--scope-boundary", "--format", "-v", "--verbose"}
        if any(arg.startswith("-") and arg.partition("=")[0] not in allowed for arg in argv):
            raise SystemExit("Parallel diagnose accepts report options only; use --output-dir")
        parse_args(["input.pdb", *argv])
    elif argv or options.fail_fast:
        raise SystemExit("Parallel rename/puppet require no command options or --fail-fast")
    if current_thread() is not main_thread():
        raise SystemExit("Parallel batch requires the main thread for cancellation")
    if not 2 <= options.batch_workers <= _cpu_limit():
        raise SystemExit("--batch-workers must fit the available CPU count (maximum 4)")
    source, output = validate_paths(options)
    inputs = sorted(p for p in source.iterdir()
                    if p.suffix.lower() in {".pdb", ".ent", ".cif", ".mmcif"})
    if not inputs or any(p.is_symlink() or not p.is_file() or p.suffix.lower() not in
                         {".pdb", ".ent"} for p in inputs):
        raise SystemExit("Parallel batch requires regular PDB/ENT files only (no symlinks)")
    count = min(options.batch_workers, len(inputs))
    failures = []
    findings = []
    successes = 0
    output.mkdir(mode=0o700)
    with TemporaryDirectory(dir=output) as temp:
        # Reserve names on the destination filesystem to catch even Unicode
        # aliases. Workers never open final names; link() cannot overwrite.
        targets = [output / f"{p.stem}{suffix}" for p in inputs]
        staging = Path(temp).resolve()
        staged = [staging / p.name for p in targets]
        for path in staged:
            try:
                path.touch(exist_ok=False)
            except FileExistsError:
                raise SystemExit(f"Parallel batch output collision: {path.name}") from None
        print(f"Batch mode: run '{command}' on {len(inputs)} structure(s); workers={count}")
        print(f"Output directory: {output}")
        policy = "stop at first failure" if options.fail_fast else "continue after failures"
        print(f"Failure policy: {policy}")
        with _pool(command, count, temp) as children:
            # One outstanding file per worker. Refill in input order so neither
            # the replay buffer nor speculative work grows with the directory.
            def submit(index: int) -> None:
                child = children[index % count]
                source_arg = str(inputs[index])
                if source_arg.startswith("-"):
                    source_arg = "./" + source_arg
                print(json.dumps([source_arg, str(staged[index]), argv]),
                      file=child.stdin, flush=True)

            for index in range(count):
                submit(index)
            for index, (path, target) in enumerate(zip(inputs, targets, strict=True)):
                child = children[index % count]
                assert child.stdout is not None
                line = child.stdout.readline()
                if not line:
                    status = child.wait()
                    if status in (-signal.SIGINT, -signal.SIGTERM):
                        raise SystemExit(128 - status)
                    if status in (130, 143):
                        raise SystemExit(status)
                    raise SystemExit(f"Batch worker stopped during {path.name} ({status})")
                out, err, reason, has_findings = json.loads(line)
                print(f"[{index + 1}/{len(inputs)}] {path.name}")
                if reason is None:
                    os.link(staged[index], target)
                staged[index].unlink()
                sys.stdout.write(out.replace(str(staged[index]), str(target)))
                sys.stderr.write(err.replace(str(staged[index]), str(target)))
                if reason is not None:
                    reason = reason.replace(str(staged[index]), str(target))
                    failures.append((Path(path.name), reason))
                    print(f"  FAILED: {path.name} ({reason})")
                elif has_findings:
                    findings.append((Path(path.name), target))
                    print(f"  FINDINGS: {path.name} has ERROR-severity findings "
                          f"(report: {target})")
                else:
                    successes += 1
                if options.fail_fast and (failures or findings):
                    raise _FailFast
                if index + count < len(inputs):
                    submit(index + count)
    return len(inputs), successes, failures, findings
