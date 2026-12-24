# WP6: clustering and directory batch performance

The largest measured gain was in GROMOS selection with many small clusters.
For mixed torsions, distance construction dominated the combined measurement.
Batch work remains sequential, including diffusion. No CLI, scientific
threshold, trajectory, logging or scheduling settings changed.

## Measurements

Local macOS Apple M3 Pro, Python 3.12.13, NumPy 2.4.6. Compared copies of
`cluster.py` and `batch.py` from `187f78c` with the checkout in one process
using `PYTHONPATH=$PWD/src ~/micromamba/envs/dvbfixer/bin/python`.
Local scratch: `tmp/performance-wp6/bench.py`, `results.txt` and cProfile
reports. Each row gives median wall milliseconds over five alternating
pairs after a parity check and warmup. Peak KiB are separate single-run
`tracemalloc` readings, excluding prebuilt inputs; they do not measure RSS.

| Synthetic workload | Before ms | After ms | Peak KiB before → after |
|---|---:|---:|---:|
| Sparse GROMOS, 100 centers (limit) | 380.91 | 1.86 | 11,336 → 1,479 |
| Mixed GROMOS, 55 centers | 9.35 | 2.66 | 7,114 → 1,479 |
| Dense GROMOS, 1 center | 7.83 | 0.87 | 7,114 → 1,479 |
| Mixed distance construction + GROMOS | 131.60 | 142.69 | 12,739 → 7,104 |
| Batch, clean | 6.75 | 6.84 | 131 → 131 |
| Batch, clean with 2,000 unrelated logs | 16.57 | 16.88 | 131 → 131 |
| Batch, verbose failures | 45.67 | 8.49 | 1,071 → 1,071 |

### Cluster

Draw three consecutive `(1200, 6)` arrays in degrees with NumPy
`default_rng(42)`: uniform −180 to 180, normal (0, 30), normal (0, 3).
Use `compute_distance_matrix` and default `gromos_cluster` (30°, 100).
The first three timings reuse the float32 matrix. Outputs matched exactly
for IDs, centers and populations. In a separate baseline profile,
distance construction took 140 of 150 ms for the mixed case. A follow-up
of 22 alternating pairs for that combined case gave median 163.46 → 160.41 ms
with overlapping interquartile ranges (154.18–174.62 and 144.72–190.37).
The five-pair slowdown reversed; combined timing is inconclusive.

Previously each round copied and thresholded the remaining square matrix.
Now one Boolean matrix records `distance <= cutoff`. Each removed column
contributes exactly once to the decrement of each row count. Selection
still uses the first maximum among available frames in ascending order.
This keeps the same result even for asymmetric inputs and avoids recomputing
floating-point distances. For N frames and K rounds, work is O(N² + KN);
the extra Boolean matrix still costs N² bytes alongside the 4N²-byte
float32 matrix. The cutoff scan repeats selection per cutoff.

### Batch

`run_directory("renumber", ...)` recursively dispatched 100 empty PDB files
across ten directories, with warm output directories, an argument-recording
stub and `StringIO` stdout. The failure stub printed 500 progress lines
and `Error: failed` then exited 2 per file. Arguments and captured output
matched. The baseline made 50,200 regex match calls. Searching split lines
backwards returns the same last decorated error and skips earlier regex
work. Full capture, line splitting and stdout-then-stderr precedence remain.
Logs without a matching error still require a full scan. Clean batches
showed no meaningful change. Unrelated logs incurred additional metadata
checks (2,213 vs 213 baseline `stat` calls); discovery remains unchanged.

## Verification and next steps

`python -m pytest -q tests/test_cluster_gromos.py tests/test_cluster_export.py
tests/test_batch.py tests/test_batch_mirror.py` passed 41 tests. These include
comparison to full recounts, ties, limits, NaNs, directed matrices, verbose
output and decorated diagnostics. Ruff passed for the changed Python files.

Measure actual trajectory reading, distance construction, cutoff scans and
exports separately on larger trajectories before changing matrix storage.
Check peak RSS and exact cutoff decisions for any blocked implementation.
For batch, measure real command and log I/O on local and shared filesystems;
the stub excludes scientific work, child processes and fd-level tee overhead.
Evaluate discovery changes against inaccessible entries and symlinks before
skipping metadata checks. These timings provide no evidence for concurrency.
