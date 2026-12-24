# MODELLER: elapsed time, memory and model quality

Local macOS arm64, MODELLER 10.8, Python 3.12. Two clean detached worktrees:
`main` at `d91a330` and `feature/performance` at `4f45104`. This comparison
predates the subsequent worker cancellation and OpenMM coordinate changes.
The host also ran other development work. Two repeats in opposite orders
are useful for spotting large differences; small timing differences are
inconclusive. These runs used the same inputs and interpreter.

## Two initial models, two loops per model

`model -n 2 --num-loops 2 --num-output 4` with default pinning, first
baseline/serial/parallel then parallel/serial/baseline. Only the parallel
arm specified `--modeller-workers 2`. The wall clock includes process
startup, logging, all output files and shutdown. Sampled resident memory
sums parent and descendants approximately every 50 ms, so shared pages
can count more than once and short peaks can be missed.

| Structure | Main (s) | Serial (s) | Parallel (s) | Main / serial / parallel peak RSS (MiB) |
|---|---:|---:|---:|---|
| 1UBQ | 6.50 | 6.03 | 4.57 | 89 / 93 / 147 |
| 1FR2 | 16.74 | 13.71 | 9.33 | 100 / 101 / 155 |
| 1TIM | 40.19 | 30.91 | 21.59 | 112 / 111 / 177 |

Values are medians. All four PDBs, `.dat` sidecars and six printed scores
per structure matched between baseline and serial and on both repeats.
Parallel repeats matched each other. Parallel sampling changes the stream
used by MODELLER and can change the ranking and coordinates.

## Geometry and withheld coordinates

The candidate checkout ran `diagnose` on all four ranks of the first
repeat per arm. All winners had zero warnings and errors. No D-Cα was
detected. **The all-rank check failed:** 1TIM parallel rank 4 had six
clashes involving A/TRP12 (largest overlap 1.40 Å) and 15 warnings.
Serial 1TIM ranks 3 and 4 had five and one warnings respectively. Both
sampling policies had one warning on 1UBQ rank 4. All 1FR2 ranks were clean.
The default ranking remains by molpdf. Diagnose any additional retained
models before downstream use.

For 1UBQ and 1TIM the input builder removed A10–13. After sampling, fit
each candidate to the original chain A on all observed Cα atoms outside
that interval. Report RMSD over the four withheld Cα atoms in Å, ordered
by molpdf. The measured coordinates were never supplied for fitting or
sampling. 1FR2 is an existing regression input without a withheld reference.

| Structure | Main and serial, ranks 1–4 | Parallel, ranks 1–4 |
|---|---|---|
| 1UBQ | 1.227, 2.447, 2.369, 2.309 | 0.815, 2.013, 2.133, 2.145 |
| 1TIM | 0.307, 2.079, 1.221, 0.906 | 1.480, 2.691, 2.950, 3.884 |

Parallel sampling improved the selected loop on 1UBQ and worsened it on
1TIM. This small panel cannot establish quality equivalence or superiority.
Keep serial mode for historical comparisons. The parallel adapter checks
for MODELLER 10.8 because it relies on that version's task layout.

## Default candidate counts

The working tree with the worker fixes was also tested with the default
one initial model, two loop variants and one saved result. Order was
1/2/2/1 workers on each input, with `--timings-json`. Unlike the first
comparison this ran alongside the fast suite. Median wall seconds:

| Structure | Serial | Two workers |
|---|---:|---:|
| 1UBQ | 3.20 | 2.95 |
| 1FR2 | 6.11 | 6.27 |
| 1TIM | 15.64 | 15.22 |

Both PDB and `.dat` matched within each mode. The serial results also
matched the original WP1 outputs. The singleton initial stage cannot run
concurrently with its dependent loops. On 1TIM that stage alone took
9.18–9.56 s serial and 10.05–10.40 s in the worker. Parallelizing the two
loops gave little overall benefit. Prefer serial for the default workload.
Local evidence: `tmp/perf2-defaults/`.

## Worker lifecycle

A separate two-input `model --input-dir … -n 4 --modeller-workers 2`
run received SIGTERM at the parent during the first initial batch.
Exit status was 143. Both compute children and the resource tracker
exited, the log drained, and input two never started. See
`tmp/perf2-cancel/`. Tests also interrupt process registration, force an
abrupt child exit and exercise the loop-stage barrier. The licensed 1UBQ
test compares each raw loop candidate with its own initial model:
only A10–13 changed during pinned refinement, all four results differed,
and output scores were ordered.

## Reproduce and check

Use the licensed environment with psutil, NumPy and Biopython, two clean
checkouts and a new output directory. The running script's tracked fixtures
provide inputs to both checkouts. Local evidence: `tmp/perf2-comparison/`.

```sh
python scripts/benchmark_modeller_workers.py /path/to/main /path/to/candidate tmp/new-comparison
python scripts/check_modeller_performance.py tmp/new-comparison --max-serial-ratio 1.10
python scripts/check_modeller_performance.py tmp/new-comparison --check-all-ranks
```

The benchmark records per-process logs, hashes, scores, measurements,
diagnostics and revisions. It checks serial equivalence, within-arm
repeatability and chirality. The checker verifies the retained output
hashes, reports quality, and fails on winner errors or recorded benchmark
failures. The example 1.10 threshold adds a per-case 10% median time
regression limit. Set it for the host and repeat count before comparing.
`--check-all-ranks` includes errors on runners-up; it exited 1 on this panel.
The scripts run on demand and require a licensed host.
