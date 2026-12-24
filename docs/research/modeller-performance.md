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
