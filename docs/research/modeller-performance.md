# MODELLER alignment performance

Local macOS measurements with MODELLER 10.8, one initial model, two loop
variants and the default fast loop refinement. Each cell reports the median
of three separate processes in seconds, measured by `--timings-json` from
command import through execution. Startup and report writing are excluded.

| Structure | Control | Direct placement | Control `align2d` | Direct initial model |
|---|---:|---:|---:|---:|
| 1TIM | 24.209 | 16.085 | 9.151 | 9.584 |
| 1FR2 | 6.999 | 6.445 | 0.613 | 3.746 |
| 1UBQ | 3.084 | 2.936 | 0.022 | 1.065 |

Elapsed time fell by 34% on 1TIM and 8% on 1FR2. The 1UBQ alignment took
only 22 ms; variation elsewhere dominates the measured difference. For each
structure all six runs matched on PDB and `.dat` bytes, final PIR after
normalizing the temporary template name, and all three printed candidate
scores. These comparisons cover the listed fixtures on one installation.

From a licensed development environment:

```bash
python scripts/benchmark_modeller_alignment.py tmp/alignment-comparison
```

Choose a new directory. The script keeps SEQRES, ATOM and TER records from
`tests/fixtures/protein_context/{1TIM,1UBQ}.pdb`, omitting chain A ATOM
records numbered 10–13. It uses `tests/fixtures/regressions/1FR2.pdb` intact.
The control disables direct placement in the child process. The script checks
which path executed and fails on any result mismatch. Use `--case 1UBQ
--repeats 1` for a quick check.

## Homology

On a fully covered 1UBQ target with `-n 1`, the existing no-loop retry
executed initial modeling twice (3.10 s total). Explicit `--no-loop-refine`
executed it once (1.36 s). Coordinates and the reported objective changed
(485.0 versus 386.7), so the default retry remains in place. This single
comparison cannot establish relative model quality. For gapped targets,
`--num-loops` controls sampling separately; reducing it can change selection.

With the same fully covered target and five initial models, the default
run built ten initial models in 10.64 s. The retry selected from the second
five. Direct AutoModel built five in 5.14 s. The best reported scores were
325.95233 and 364.80209 respectively. A separate ten-model AutoModel control
matched the five direct scores in positions 1–5 and the five retry scores
in positions 6–10, in order. Its selected PDB matched the retry byte for
byte. This explains why reusing the first five would change this result.
The GUI exposes direct AutoModel as an explicit choice under Loop refinement.

## Optimizer breakdown

In a separate 1TIM run, timing MODELLER 10.8 optimizer calls across initial
and loop modeling attributed 8.24 s to molecular dynamics (39 calls) and
5.42 s to conjugate gradients (37 calls) out of 18.01 s. Initial modeling
alone took 10.66 s including 6.22 s in `AutoModel.refine`. These nested
durations overlap the optimizer totals. Output PDB and `.dat` matched the
direct-placement run byte for byte. The loop MD control leaves initial
refinement unchanged. No optimization schedule was shortened for this test.

## Native workers

The MODELLER 10.8 `AutoModel` control used the WP1 gapped 1UBQ PIR and
four initial models. Timed from worker setup through `make()` in separate
directories, serial runs took 5.09 and 4.38 s; two `LocalWorker` processes
on a loopback-only `Job` took 2.83 and 2.99 s. All four models succeeded
each time. Within each mode, candidate scores and all 602 coordinate records
per model repeated exactly; the `EXPDTA` timestamp varied.

Serial selected model 3 (353.43332), while the parallel control selected
model 4 (359.10825). MODELLER's `ModelTask` and `LoopTask` perturb the
random stream by task index. This is a separate sampling policy. The
default remains serial.
The control exercised stock AutoModel only; it cannot establish a speedup
for one initial model, pinned loops or the complete GUI workflow.
Local artifacts: `tmp/performance-wp2/`.

## Opt-in local processes

See the [three-structure comparison](performance-comparison.md) for peak
memory, default counts and the failed all-rank clash check.

`model`, `homology` and `zbs` accept `--modeller-workers 1` (default)
through `8`. When a batch can have multiple candidates and the requested
limit exceeds one, MODELLER 10.8 supplies ModelTask and LoopTask objects.
Each candidate runs in a fresh spawned interpreter with private pipes,
without a listening socket. The parent collects results in submission
order. It waits for the initial models, then runs loop refinement.
If each model has fewer loop variants than available workers, the parent
groups variants from successive models, preserving each model's restraints
in a private snapshot. One worker limit applies to each invocation.
Allow for concurrent jobs and the memory of independent MODELLER processes.
Small batches can lose time to interpreter startup.

The implementation depends on the MODELLER 10.8 task argument layout.
The parent writes shared restraints; initial candidates use separate
schedule filenames. The CLI starts the POSIX resource tracker before
redirecting stderr to avoid hanging on log drain. Tests cover failure,
lost workers, SIGTERM cleanup, ordering and a real four-output CLI run.

Local M3 Pro, macOS, 1UBQ A10–13 deletion from the alignment benchmark,
`model -n 4 --num-loops 2 --num-output 8 --timings`, default pinning.
Elapsed seconds include interpreter launch and writing all eight outputs.
Run order was 1, 2, 4, 2, 1 workers.

| Workers | Wall seconds | `modeller.make` seconds | Winning candidate |
|---:|---|---|---|
| 1 | 10.87, 9.97 | 10.10, 9.07 | BL00020004 |
| 2 | 6.84, 7.04 | 5.94, 6.15 | BL00020003 |
| 4 | 5.68 | 4.84 | BL00020003 |

All eight PDB and `.dat` pairs matched byte for byte across the three
parallel runs. Both serial repeats also matched each other. Independent
OpenMM readback found zero D-Cα in both sets of eight. These checks do
not establish equivalent quality across sampling policies. Fully covered
1UBQ Homology with six initial models and `--no-loop-refine` took 6.22 s
serial and 4.12 s with two workers (one run each, different winners).
The no-loop retry and `zbs --no-solvent` with a log file also completed
using two workers. Local evidence: `tmp/performance-workers/`.
