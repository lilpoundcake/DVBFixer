# Performance review: WP0–WP8

Local macOS arm64 measurements, December 2026. Each comparison applies to the
named workload. Stage timings overlap when a stage calls another stage. The
speedups below cannot be added or applied to an entire workflow.

## Third pass: measurements against `cceae94`

- [MODELLER scheduling](performance-schedules.md): group independent
  variants when workers would otherwise sit idle. Keep CG and MD settings.
- [Parallel diagnose](performance-scientific-batch.md): 1.24–2.07× on 24
  copies of 1UBQ with two workers and Python steric checks.
- [Mol* contacts](performance-contacts.md): 1A3N row selection fell from
  29.7 to 1.1 ms with viewer actions stubbed.
- [Cluster distances](performance-distances.md): mixed 1,200 × 6 torsion
  matrix construction fell from 154 to 128 ms.
- [OpenMM contexts](performance-openmm-context.md): platform changes affected
  coordinates and gave inconsistent timings. [Solvated 1UBQ](performance-solvent.md)
  spent 57.99 s in the two minimization phases.
- [Inference](performance-inference.md): CPU refinement accounted for 79.5%
  of the archived Mac job time. GPU sampling settings remain unchanged.

## Second pass: CPU, GUI and automated comparisons

- [MODELLER cost and quality comparison](performance-comparison.md): 18
  runs against `main` and two sampling modes. All selected models passed
  diagnostics. The all-candidate check failed on 1TIM parallel rank four.
- [CG and MD](performance-modeller-optimizer.md): no redundant pass identified.
  Keep the original schedules and serial default.
- [OpenMM](performance-openmm.md): on 1TIM, restraint construction fell
  from 40.3 to 10.1 ms with identical serialized forces. Whole-command
  performance still depends heavily on hydrogen placement.
- [Pairwise Web Worker](performance-web-worker.md): asynchronous calculation
  at 250,000 residue pairs or more keeps the UI responsive during traceback.
- [Mol*](performance-molstar.md): faster chain extraction during structure
  loading. Browser painting and contact computation remain separate costs.
- [File workers](performance-batch-workers.md): bounded POSIX parallelism
  for default `rename` and `puppet`, with ordered publication and logs.

## First pass

| Area | Measured result | Decision |
|---|---|---|
| WP0 [Instrumentation](../batch-mode.md#measuring-elapsed-time) | CLI self/inclusive times and call counts; managed jobs retain the eight largest self times | Use the same options on each comparison arm. |
| WP1 [MODELLER alignment](modeller-performance.md) | 1TIM model 24.21 → 16.08 s | Skip `align2d` only for unambiguous exact protein placement. |
| WP2 [Homology and workers](modeller-performance.md#opt-in-local-processes) | Fully covered 1UBQ 10.64 → 5.14 s with explicit AutoModel; gapped 1UBQ with eight outputs 10.42 → 6.94 s with two workers | Preserve serial defaults. Expose loop counts, AutoModel and parallel sampling explicitly. |
| WP3 [Preparation and OpenMM](#wp3-preparation-and-openmm) | 1TIM no-solvent ZBS mean 15.91 → 10.21 s | Index hydrogen bonds within one detection pass and residue names within one conversion. |
| WP4 [GUI alignment](performance-wp4.md) | 2,000-residue pairwise calculation 216 → 132 ms in Node; 1,000-column hover 57.8 → 2.9 ms and 10 × 600 Homology drag preview 342 → 8 ms in Chrome | Roll score rows, isolate hover updates and memoize Homology cells. |
| WP5 [Sequence placement and startup](performance-wp5.md) | Six 5J13 alignment calls 284 → 12.6 ms | Compute only feasible placements, preserve tie evidence, defer XML imports. |
| WP6 [Clustering and batch](performance-wp6.md) | Sparse GROMOS selection 381 → 1.86 ms; verbose failures 45.7 → 8.5 ms | Incrementally update neighbor counts and scan failed logs backwards. Combined distance and clustering timing remains inconclusive. |
| WP7 [Workspace jobs](performance-wp7.md) | Warm listing of 1,000 completed jobs about 6% faster | Remove redundant filesystem probes. Keep authorization, quota and fresh record reads. |
| WP8 [Diffusion](#wp8-diffusion) | Reading a four-candidate 1GC1 bundle 4.99 → 0.67 s | Cache static schema metadata; verify every payload independently. |

## Integration checks

The combined checkout passed a further control/direct pair for each WP1
structure. The direct PDB and `.dat` bytes, normalized PIR and all three
candidate score lines also matched the original pre-optimization runs.
The non-slow Python run passed 2,540 tests with three optional Torch/Biotite
skips and 33 slow cases deselected. A subsequent focused run covering the
last hydrogen-neighbor guard and naming test passed 381 tests. The final
GUI run passed 531 tests, type checking, lint, build and standalone server
smoke. These checks cover one local installation.

## WP3: preparation and OpenMM

On `tests/fixtures/protein_context/1TIM.pdb`, profiling `zbs --no-solvent`
identified 11,285 parent lookups and 11,325 sibling lookups scanning topology
bonds. The detector now builds a local index at the first hydrogen and
converts each accessed coordinate to nm once per call. A topology rebuild or
repair therefore cannot reuse stale coordinates or atom indices. The scan
keeps bond encounter order and same-residue coincidence checks. Repositioning
still reads the current coordinates. No changes were made to H stripping,
force fields, OpenMM iteration limits, restraint strengths or chirality checks.

Five alternating in-process comparisons against `187f78c` on the same
OpenMM-loaded ZBS outputs gave these medians:

| Workload | 1UBQ, 1,231 atoms | 1TIM, 7,517 atoms |
|---|---:|---:|
| Misplaced-H detection | 103 → 6.95 ms | 2,507 → 41.6 ms |
| AMBER naming | 13.65 → 7.90 ms | 314 → 59 ms |
| CHARMM naming | 13.60 → 8.11 ms | 284 → 55 ms |

Ordered findings matched before and after moving every 51st H (starting with
the first) to `(50,50,50)` nm in private copies. Both implementations repaired
13 and 75 hydrogens respectively, with identical resulting coordinates.
The naming comparison checked complete conversion results. Its former
per-residue scan now uses the first name per model, residue identity and altloc.

The standalone hydrogen change was also compared in four separate 1TIM
`zbs --no-solvent` processes in baseline/updated/updated/baseline order.
CLI totals were 17.07/11.14/9.29/14.75 s. All four outputs had 7,517 atoms
and zero postflight errors. This small, load-sensitive comparison does not
establish coordinate reproducibility across independent OpenMM runs.
On `diagnose tests/fixtures/protein_context/5j13_selected.pdb`, the median
of three fresh processes per arm fell from 3.46 to 1.14 s. Exit status 1 and
all 886 combined output lines after removing the run header matched.
Local comparison scripts and profiles: `tmp/performance-wp3/`.

Remaining costs include context creation, H placement and minimization.
Solvated systems and other machines require separate measurements.

## WP8: diffusion

`read_published_bundle` on retained cc94 MPS results spent 10 of 16 profiled
seconds resolving type hints 230,486 times on 1KTZ. The decoder now caches
up to 128 immutable field descriptions by class and checks plain string
fields directly. It still checks missing and unknown fields, value types,
constructors, digests and evidence on every read. No input, coordinates,
admission decision or validation result enters the cache.

Three alternating warm reads per version, comparing the original decoder
from `187f78c` with the updated decoder, gave these median seconds. The
complete returned objects matched on each read.

| Retained bundle | Published candidates | Status | Before | After |
|---|---:|---|---:|---:|
| 1GC1 | 4 | success | 4.99 | 0.67 |
| 1AHW | 1 | success | 3.09 | 0.50 |
| 1KTZ | 5 | validation_failed | 7.16 | 1.08 |

Source: `tmp/real-complex-cc94-2026-11-06/managed-execution/`; local
measurements: `tmp/performance-wp8/`. This exercises bundle reading without
a supplied resume request. Full resume also rechecks the supplied inputs.
No new GPU samples were generated. The ten retained top-level sampler traces
reported 500 MPS updates each, 0.94–2.83 s loading and 111.57–792.35 s wall
time. Optimizing model loading alone has limited upside on these cases.
Use `--timings-json` to separate preparation, preflight, runner, validation,
publication and resume. The external runner includes sampling and refinement;
its wall time cannot be attributed entirely to GPU kernels. Preserve independent
checks, fallback policy, process separation and the frozen update schedule.
