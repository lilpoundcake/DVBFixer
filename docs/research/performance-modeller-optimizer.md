# MODELLER 10.8 optimizer costs and restraint reuse

2026-12-24 · macOS · dvbfixer base `4f45104` · MODELLER 10.8 r13157, Python 3.12

The experiments used the shared working tree during concurrent development.
They were not isolated runs of a clean checkout.

**Keep the serial sampling schedule.** I found no redundant CG or MD pass
that can safely be dropped. One narrower opportunity is to reuse the
initial restraint file when Homology retries after finding no loops. This
saved about 0.2 s of setup on fully covered 1UBQ. End-to-end improvement
was inconsistent. These are local observations; no production changes.

## Where time goes

Existing `tmp/performance-wp1/deep/{case}/report.json` measurements from
`deep.py`, in seconds. CG and MD are disjoint; `initial` and `loops`
already include optimizer time. Each row represents one invocation.

| Case | Command | Initial | Loops | CG (calls) | MD (calls) | CG + MD / command |
|---|---:|---:|---:|---:|---:|---:|
| 1UBQ A10–13 deletion, model | 3.076 | 1.227 | 1.027 | 0.792 (33) | 1.258 (39) | 67% |
| 1TIM, model | 18.009 | 10.655 | 3.805 | 5.418 (37) | 8.235 (39) | 76% |
| Covered 1UBQ, Homology `-n 1` | 2.734 | 2.150 | 0.020 | 0.622 (18) | 1.499 (14) | 78% |

For a fresh serial `model tmp/performance-wp1/1UBQ.pdb` run with default
sampling, I timed `ConjugateGradients.optimize` and `MolecularDynamics.optimize`
and their nested `_modeller.mod_cg_optimize` and `mod_md_optimize` calls
with `perf_counter_ns`. I recorded selection size, `nonbonded_sel_atoms`,
arguments and optimizer `step` after each return. Local evidence:
`tmp/perf2-optimizer/{trace.json,timings.json,result.pdb,result.dat}`.
The final PDB and `.dat` matched WP1 deep 1UBQ byte for byte.

| Selection and context | CG calls | CG ms | MD calls | MD ms |
|---|---:|---:|---:|---:|
| Initial, 602 atoms | 9 | 474 | 7 | 773 |
| Loop, 28 atoms, selected pairs only (both candidates) | 12 | 117 | 16 | 114 |
| Loop, 28 atoms, including environment (both candidates) | 12 | 336 | 16 | 476 |

The native calls took 2.285 of 2.289 s inside `optimize` (99.8%).
The 4.2 ms difference includes instrumentation. This bounds the opportunity
inside these Python wrappers on this run; it says nothing about restraint
construction or other work outside `optimize`. Command time was 3.418 s.

## Why repeated calls matter

Source inspected: installed `modeller/automodel/{automodel,loopmodel,refine}.py`,
the two optimizer classes, and dvbfixer's `model/modeller_run.py`,
`model/modeller_classes.py` and `homology.py`.

* `AutoModel.single_model` randomizes each initial model. One
  `single_model_pass` runs the model-specific `autosched.normal` schedule,
  then `refine` and `finish_refine`. The retained 1UBQ `.sch` has eight
  CG stages with changing restraint ranges or weights. Initial
  `refine.very_fast` runs 3 × 50 + 4 × 300 MD steps, followed by one CG
  call capped at 200. All nine CG calls reported 1–98 steps. A lower cap
  above the observed steps saves no iterations here; lower caps risk
  truncating other trajectories.
* `LoopModel.build_seq` builds the starting loop by interpolation.
  The surrounding coordinates come from the optimized initial model.
  `PinnedLoopModel.select_loop_atoms` limits loop refinement; initial
  modeling still optimizes the full selection. Restricting that stage
  would change the environment and contact relaxation.
* `single_loop_model` randomizes each loop candidate once, then calls
  `optimize_loop` with `nonbonded_sel_atoms` **2 then 1**. The second pass
  starts from the first pass's result and includes surrounding atoms in
  interactions. Each pass here ran five scheduled CG calls, `refine.fast`
  (4 × 100 + 4 × 400 MD steps), then tighter CG (`min_atom_shift` 0.00001
  versus 0.001, cap 1000). Final CG reported 117, 101, 229 and 119 steps.
  Even the repeated 1000 K temperature crosses from equilibration to
  sampling with different iteration and equilibration counts; velocities
  carry forward within each annealing run.
* Thus 7 + 2 × 2 × 8 = 39 MD calls and 9 + 2 × 2 × 6 = 33 CG calls.
  `--md-level` sets `loop.md_level` only. `none` still leaves initial MD
  and both loop CG passes. Cutting passes, candidates or temperatures,
  or changing worker mode, requires separate sampling evaluation.
  Final energy evaluations supply scores and profiles used for output;
  retaining just the last CG return would need independent validation.

## Homology retry: reuse restraints only

`LoopModel.multiple_models` completes the initial batch before `build_seq`
checks loop selection. Stock selection uses alignment gaps, length bounds
and extensions, then filters to standard residues. A simple gap count
cannot replace that test. `_make_model_with_loop_fallback` retries with
AutoModel on the specific no-loops exception. The [WP1 controls](modeller-performance.md#homology)
show that direct AutoModel and the retry select from different samples.
Keep both batches for the current default. `model` already has its own
zero-gap shortcut.

`AutoModel.__init__(csrfile=...)` disables restraint creation. `homcsr`
still checks the alignment and builds the initial model; `rd_restraints`
loads the supplied file. In scratch only, I passed `csrfile='target_A.rsr'`
to `TimedAutoModel` on retry, preserving the original environment, initial
generation and both batches. I saved the first `.rsr` before retry in both
arms. `build_seq` switches `self.csrfile` to `.lrsr` before selection, so
the post-exception attribute cannot identify the original `.rsr`.

Each arm used a fresh process and workdir with `homology
tmp/performance-wp1/homology.fasta --template tests/fixtures/protein_context/1UBQ.pdb
-n N -o test --keep-workdir --timings-json report.json`. Local directories
under `tmp/perf2-optimizer/` in run order:

| Arm | `modeller.restraints` s, both batches | Retry s | Command s | Winner / printed molpdf |
|---|---:|---:|---:|---|
| control1 | 0.443 | 1.366 | 3.028 | 1 / 485.00931 |
| reuse1 | 0.260 | 1.214 | 2.951 | 1 / 485.00931 |
| reuse5 | 0.259 | 7.902 | 18.008 | 3 / 325.95233 |
| control5 | 0.485 | 6.481 | 14.064 | 3 / 325.95233 |

Within each pair, the first and regenerated restraint files were byte
identical. All retry candidates matched in ATOM/HETATM bytes and printed
scores; raw candidate headers differed in `EXPDTA` and alignment remarks.
Both final PDB and `.dat` pairs matched byte for byte. One pair per count
on the same protein cannot establish general equivalence or a wall-time
gain. The five-model reuse run was slower overall.

If pursuing this, capture the initial restraint path before `make()`,
require a freshly generated file owned by the same invocation and chain,
and fall back to ordinary regeneration on uncertainty. Avoid cross-job
caching. Test independent chains, supplied PIRs, multiple templates,
heterogens, failed candidates and worker mode separately. Compare
restraint bytes, all candidate scores at full precision, coordinates,
failure ordering, winners and final artifacts across repeated paired runs.
Until then, prioritize profiling restraint generation on larger inputs;
this retry optimization does nothing for ordinary gapped `model` runs.
