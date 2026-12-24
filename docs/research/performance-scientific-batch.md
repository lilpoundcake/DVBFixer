# POSIX directory workers for `diagnose`

Serial execution remains the default. For example, with two available CPUs,
a flat directory of regular PDB/ENT inputs and a **new** destination:

```bash
dvbfixer diagnose --input-dir input --output-dir reports \
  --batch-workers 2 --format json --log-file diagnose.log
```

The parallel route accepts the full spellings of the diagnostic report options
(including `-v`), plus `--fail-fast`. Use one worker for recursive input, CIF,
symlinks or an existing destination. The destination must be outside the input
tree with an existing parent. Keep log and timings files separate from both
trees. The `rename` and `puppet` worker restrictions remain unchanged.

## What is bounded

- At most four workers, subject to CPU count, available affinity, Slurm
  CPUs per task and the Linux `cpu.max` quota when available. Each worker
  processes one file at a time. OpenMP, common BLAS runtimes, NumExpr and
  OpenMM CPU thread settings are set to one in diagnostic children before
  scientific imports. The parent environment stays unchanged. Memory use
  still scales with structure size and worker count; there is no RAM quota.
- The parent reserves names on the destination filesystem, including checks
  for colliding stems. Each worker has private temporary storage. Only the
  parent publishes reports, using no-overwrite hard links in sorted order.
  Exit 1 from `diagnose` publishes the completed findings report and makes
  the batch exit 1. Load errors and exceptions publish nothing for that input.
- `--fail-fast` stops at the first finding or failure in input order. Later
  inputs may already be running. Their results are discarded, and the serial
  summary counts them as unprocessed. SIGINT/SIGTERM terminate worker process
  groups (including Probe), reap workers and propagate status 130/143. Already
  published reports remain. Python output is replayed in order; native writes
  go directly to the stderr tee and may interleave. `--timings-json` measures
  aggregate parent execution, including worker startup and shutdown.

## Local measurement

macOS 26.6.2 arm64, conda-forge Python 3.12.13, `dvbfixer` environment,
source on `PYTHONPATH`. The input directory held 24 separately named copies
of `tests/fixtures/protein_context/1UBQ.pdb`. Probe was absent, so the Python
steric fallback ran. Each measurement used a fresh `python -m dvbfixer.cli`
process with the options above, a separate destination and log, and captured
stdout/stderr. OpenMP, OpenBLAS, MKL, Accelerate and OpenMM CPU thread limits
were one for both arms. Elapsed wall time includes interpreter startup and
logging; file comparisons were outside the timed interval.

| Pair | Order | Serial (s) | Two workers (s) | Serial / parallel |
|---|---|---:|---:|---:|
| 1 | 1, 2 | 1.922 | 1.298 | 1.48× |
| 2 | 2, 1 | 2.765 | 1.335 | 2.07× |
| 3 | 1, 2 | 3.785 | 3.049 | 1.24× |

All six invocations returned 0, logged 24 successes and produced the same
24 filenames and byte-identical JSON as the first serial run. Local evidence:
`tmp/perf3-batch/results.json`, `run0` through `run5` and sibling logs.
The wide variation and repeated single input limit extrapolation to other
hosts, workloads, worker counts or a real Probe installation.

`tests/test_batch_diagnose_workers.py` separately compares serial and parallel
text/JSON reports for clean, coincident-atom and malformed inputs, including
Unicode filenames, relative paths and fail-fast. A stand-in Probe process
checks thread settings, scratch isolation and process-group cancellation.
