# Per-file batch workers

`--batch-workers` defaults to 1. The POSIX CLI accepts 2–4 for `rename`
and `puppet` with their default command options:

```sh
dvbfixer rename --input-dir structures --output-dir new-results \
  --batch-workers 2 --log-file rename.log
```

Use a flat directory of regular PDB/ENT files, a new output directory
outside the source tree, and existing parent directories. The destination
filesystem must support hard links. Symlink inputs, CIF/mmCIF, recursive
mode, command-specific flags and `--fail-fast` are rejected with multiple
workers. Use one worker for strict stop-at-first-failure execution, including
`diagnose` findings. In both sequential batch loops, cancellation exits 130
and 143 propagate immediately, including MODELLER's SIGTERM exit.

## Safety and scope

- Both commands are single-output Python text transforms. Workers call the
  same command entry points. The PDB/ENT path has no CIF conversion, external
  executables, GPU work, sidecars or internal thread pools. Parallel mode
  resolves the CLI command from the registry; callers injecting a custom
  `command_main` should use the default sequential API.
- Each isolated Python interpreter receives at most one outstanding input.
  The parent caps the count by input count, checks CPU count and affinity
  where available, and respects `SLURM_CPUS_PER_TASK` and the Linux root
  cgroup v2 `cpu.max` when present. Choose a smaller count for other scheduler
  limits, nested quotas, or memory pressure: `rename` reads whole files into
  memory. The cap applies per invocation.
- The parent creates the output directory exclusively, reserves every name
  in a private staging directory on that filesystem, and links each finished
  file into place without replacement. Failed files remain unpublished.
  A rejected collision can leave an empty output directory. As with ordinary
  CLI jobs, keep inputs and parent directories stable during the run.
- The parent replays command messages and publishes in filename order.
  `--log-file` uses the normal descriptor-level tee. Logs and timing files
  must be outside both trees; shared hard links and symlinks are refused.
  `execute` measures elapsed time across the pool. A slow early file can
  delay replay and worker refill.
- SIGINT/SIGTERM during worker execution stops dispatch, kills and reaps
  children, and cleans staging. Already published files remain. Worker
  crashes or publication failures abort the batch; normal command failures
  retain the usual per-file summary and continuation. SIGKILL or host
  failure can leave staging behind; use a fresh destination on retry.

## Local check

On macOS, Python 3.12.13, one CLI run per count on 12 synthetic PDB files
(50,000 repeated HIE atom records each), `rename` with logging took 0.56 s
at 1 worker, 0.44 s at 2 and 0.29 s at 4. All output bytes matched the
sequential run. This single ordered smoke includes process startup and may
benefit from filesystem caching. Small inputs may run faster sequentially.
See `tests/test_batch_workers.py` for CLI parity, cancellation, collision
and failure tests.
