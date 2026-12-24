# P1 — Local diffusion inference costs (2026-12-24)

**Prioritize CPU refinement for elapsed time on the retained Mac workload.**
It accounts for 79.5% of summed job time. Inside the raw sampler, denoising
dominates (83.5%). Even halving denoising time would save only 5.2% of these
jobs' total time if everything else stayed constant. Short jobs differ:
1BRS spent 82.5 of 143.0 seconds denoising.

Read-only review at `cceae94`. No sampling, model changes, downloads or
new scientific comparisons. The supported `protpardelle-1c-cc94-mps-v1`
launcher under `dvbfixer/candidates/0a04b3f8995c400da470b32d3c232088/`
passed `--preflight` by explicit path (absent from the active PATH).
Native arm64, Python 3.12, Torch 2.6.0, MPS kernel probe, fallback disabled,
pinned checkpoint/config and isolated OpenMM 8.5.2 CPU refinement passed.
This tests readiness only. Protenix v1 requires Linux/CUDA; its figures below
come from archived A100 runs.

## cc94 MPS

The local analysis `python -B tmp/perf3-inference/profile.py` reads ten
`diagnostics.tar.gz` archives and adjacent `job.json` files under
`tmp/real-complex-cc94-2026-11-06/` (managed execution plus 1N8Z follow-up).
`tmp/perf3-inference/metrics.json` retains member paths and individual timings.
Each job ran seeds 7, 101–104; 55 independent gaps × five seeds gave 275
summaries with 500 updates each, MPS and fallback disabled. Includes all
retained seeds irrespective of geometry. Seconds summed across seeds:

| Case | Gaps/seed | Job | Raw | Denoise within raw | Load within raw | Refinement |
|---|---:|---:|---:|---:|---:|---:|
| 1N8Z | 4 | 947.6 | 178.3 | 156.0 | 6.1 | 535.1 |
| 1AHW | 6 | 5507.6 | 326.6 | 245.0 | 9.8 | 4914.5 |
| 1BRS | 2 | 143.0 | 88.9 | 82.5 | 3.1 | 18.7 |
| 1G9M | 3 | 689.0 | 145.0 | 121.3 | 4.7 | 421.5 |
| 1GC1 | 3 | 1061.2 | 158.4 | 123.6 | 4.8 | 774.9 |
| 1HE8 | 10 | 7569.6 | 491.3 | 405.0 | 15.5 | 6734.4 |
| 1I2M | 6 | 1498.6 | 309.8 | 252.7 | 9.6 | 1038.8 |
| 1JPS | 6 | 1278.4 | 286.3 | 240.5 | 9.4 | 838.6 |
| 1KTZ | 8 | 1196.1 | 378.4 | 337.0 | 13.4 | 677.5 |
| 9CQD | 7 | 1618.8 | 332.7 | 286.6 | 11.3 | 1136.0 |
| Total | 55 | 21509.8 | 2695.6 | 2250.2 | 87.7 | 17090.0 |

Job = finished minus started. Each seed's raw wall matches the sum of its
gap summaries; subtract raw from cumulative refined result once
(`independent_gaps.py`, `runner_refinement.py`). Refinement includes its
stage checks. The unassigned 1724.3 s (8.0%) can include preparation,
process startup, validation, publication and storage. No finer attribution
is available from subtraction. 1HE8 and 1AHW account for 68% of refinement.

In `deploy/protpardelle-1c/checkpoint_gap_smoke.py::_run_staged`, device
synchronization bounds the denoising interval including hooks and host work.
Median per gap: 9.58 s raw, 8.13 s denoising (~16.3 ms/update), 0.316 s load.
For position-vector lengths 35–100, 101–150, 151–200 and 201–389 the
denoising medians were 7.96, 8.17, 8.30 and 8.38 s (120/60/35/60 samples).
These repeated contexts cannot establish a scaling law. Maximum sampled MPS
driver allocation was 1.34 GiB; sampling can miss transient peaks. Neither
GPU utilization nor kernel time is measured here.

## Protenix v1 CUDA

[9CQD records](9cqd-protenix-cc89-results.json), cells X0/X1, `attempt-1`
only, seeds 7/19/42/101/202. [Study protocol](9cqd-protenix-cc89-comparison.md):
A100-SXM4-40GB, 200 updates, one recycle, bf16, Reference refinement.
Seconds per seed, medians with raw range; deltas computed before taking medians.

| Cell | Raw (range) | Added refinement | Cumulative |
|---|---:|---:|---:|
| X0 without reinjection | 86.32 (84.15–91.90) | 1282.31 | 1368.88 |
| X1 with reinjection | 84.73 (84.51–86.36) | 185.39 | 270.12 |

X1 maximum reported CUDA allocation was 2.84 GiB. Model load is null.
`deploy/protenix-v1/checkpoint_gap_smoke.py` starts timing before runner
construction, data loading and prediction. Raw totals cannot isolate callback
cost, prove a speedup from reinjection or rank hardware across these cohorts.

## Engineering priorities and limits

1. Instrument the serial boundaries in `cc94_runner.py` first: preflight,
   independent gap assembly, refiner startup, CPU work, validation and
   publication. For throughput, evaluate overlapping one isolated CPU
   refinement with the next seed's MPS work only where scheduling permits.
   Bound the queue and shared memory, preserve ordered validation, cancellation,
   failure evidence and publication. CPU contention and speculative work can
   erase gains. Keep Protenix's combined process layout intact.
2. Profile host synchronization before proposing kernel changes. cc94's
   `_RelativePositionProbe` consumes two `torch.equal` booleans per update;
   MPS trajectory copying is already disabled. Keep every check. Protenix's
   `_TracingCallback` constructs index/target tensors and reads a scalar via
   `.item()` each update. A candidate is request-local reuse of immutable
   index/target tensors keyed by device and dtype, retaining every error
   measurement and failure check. Neither cost has an isolated timing.
3. cc94 reloads per gap, including a second strict checkpoint load after the
   upstream non-strict loader. Even eliminating all measured loading would
   recover at most 3.25% of raw time or 0.41% of job time. Avoid persistent
   model state for this gain. Preserve strict checks and per-invocation seeding.

These are hypotheses. Require paired same-host frozen replays before adoption:
unchanged inputs, seed order, precision, steps, contexts, hooks and refinement;
compare native arrays, raw/refined PDB hashes, fixed observations, trace
semantics, gates and bundle readback, retaining failures and original expected
hashes. Report timing and memory separately. No changes to frozen profiles,
batch shapes, fallback, scientific gates or historical qualification follow
from this analysis.
