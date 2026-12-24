# MODELLER 10.8: filling idle workers and assessing shorter schedules

## Parallel refinement

On macOS arm64 with Python 3.12, compare `cceae94` to grouped execution
using identical worker counts. All initial models finish before loop
refinement starts. If there are multiple initial models and fewer variants
per model than worker slots, the parent collects variants in submission
order across successful initial models. Each starting model needs a private
copy of its `.lrsr` because MODELLER replaces that file at every iteration.
The model, selection and schedule are copied together so subsequent parent
mutations cannot change pending work. MODELLER excludes the job from that
copy. Each child still starts fresh with the original model and variant IDs.

| Input | Initial × variants | Workers | Wall s before → after | Parallel loop s before → after |
|---|---:|---:|---:|---:|
| 1UBQ | 4 × 2 | 4 | 6.62 → 5.22 | 3.08 → 1.66 |
| 1FR2 | 3 × 2 | 3 | 10.07 → 9.23 | 3.37 → 2.36 |
| 1UBQ Homology | 3 × 1 | 2 | 9.03 → 7.03 | 4.18 → 2.71 |
| 1TIM | 2 × 1 | 2 | 21.76 → 19.96 | 3.79 → 1.97 |

Use the [same inputs](performance-comparison.md) and `model -n N
--num-loops K --num-output N_TIMES_K --modeller-workers W --keep-workdir
--timings-json timings.json`. Homology used the complete 1UBQ sequence
and gapped template, saving the winner. The 1UBQ model row is the median
of two runs per arm in reversed order; others are single pairs. Other
development work ran concurrently. Logs, harness and `summary.json` are in
`tmp/perf3-loop/`. Raw loop atom records through column 54, printed scores
and published PDB and `.dat` bytes matched within each comparison. The
final partial batch now runs inside the final successful `build_seq`
for inclusive timing. The licensed test covers a 3+1 split and pinning.

Parent copies cost memory and CPU. A fatal preparation or worker exception
can leave fewer intermediate models in the work directory since queued
variants may never start. Pending tasks and private restraint snapshots
are discarded on exception. Ordinary candidate failure records still enter
MODELLER's usual filtering. This change targets existing parallel runs;
serial and parallel sampling continue to use different random streams.

## Serial schedule experiment

Run `python scripts/benchmark_modeller_schedules.py tmp/new-schedules`
in the licensed environment. Two repeats in opposite orders, one initial
model and two ranked outputs each. Each experimental arm changes one
setting in an isolated Python process. Median CLI seconds exclude startup.
Numbers in parentheses are selected A10–13 Cα RMSD in Å after fitting
observed chain A. 1FR2 has no withheld reference.

| Input | Default | Fast initial CG | Omit initial MD | Very fast loop MD |
|---|---:|---:|---:|---:|
| 1UBQ | 3.59 (1.241) | 3.36 (0.797) | 2.60 (2.469) | 3.24 (1.341) |
| 1FR2 | 6.85 | 7.19 | 5.38 | 6.65 |
| 1TIM | 16.39 (0.408) | 16.53 (0.316) | 11.34 (0.407) | 17.44 (0.465) |

Both ranks repeated byte-for-byte within each arm. None had diagnostic
errors. Omitting initial MD almost doubled the selected loop RMSD on 1UBQ
and introduced warnings on 1FR2. Faster CG introduced a warning on the
1UBQ winner. Neither shorter CG nor very fast loop MD reduced elapsed time
consistently. Keep all production schedules unchanged. Retained evidence:
`tmp/perf3-schedule-comparison/`.
