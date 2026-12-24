# OpenMM context and hydrogen-placement timings

Base `cceae94`, macOS, Python 3.12, OpenMM 8.5.2, December 2026.
Default platform selection used OpenCL. No production settings changed.

## Measurement

The local harness `tmp/perf3-context/profile.py` runs `cli.main()` serially
in one process per command line below. It times `Modeller.addHydrogens`,
`ForceField.createSystem`, `Context.__init__`, `Context.getState` and
`LocalEnergyMinimizer.minimize` with `perf_counter`. Wrappers must preserve
signatures with `functools.wraps`: OpenMM checks default arguments by
introspection. An initial run without this failed and is excluded (`base.log`).

```sh
p=tmp/perf3-context/profile.py
micromamba run -n dvbfixer env PYTHONPATH=$PWD/src python "$p" \
  1UBQ-prepare-a 1UBQ-minimize-a 1TIM-prepare-a 1TIM-minimize-a
micromamba run -n dvbfixer env PYTHONPATH=$PWD/src python "$p" \
  1TIM-prepare-b 1TIM-minimize-b 1UBQ-prepare-b 1UBQ-minimize-b \
  1TIM-prepare-c 1TIM-minimize-c 1UBQ-prepare-c 1UBQ-minimize-c \
  1TIM-prepare-d 1TIM-minimize-d 1UBQ-prepare-d 1UBQ-minimize-d
```

Each prepare uses `tests/fixtures/protein_context/<ID>.pdb` with default
legacy settings. Each minimize uses the same prepared `a` PDB and associated
`.dat` for that ID, `--no-solvent`, default 1000 iterations per phase.
Python `random.seed(42)` was reset before each CLI invocation in the harness.
OpenMM and PDBFixer seed handling remained unchanged. Both PROPKA and Reduce
completed. All 16 outputs passed `assert_all_l` on reload, with 1,231 and
7,517 atoms respectively. The final systems protected 70 and 440 Cα centers.

Median milliseconds across b/c/d (`repeat.log`); CLI time excludes interpreter
startup. The three columns following Add H are nested inside it. Final context
is the separate simulation constructor's OpenMM context. Each column has
its own median.

| Input | CLI | Total | Add H | H system | H context | H minimizer | Final context | Phase 1 | Phase 2 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1UBQ | prepare | 869 | 278 | 51 | 29 | 120 | — | — | — |
| 1UBQ | minimize | 1003 | 249 | 58 | 24 | 111 | 26 | 261 | 270 |
| 1TIM | prepare | 3567 | 1251 | 272 | 149 | 424 | — | — | — |
| 1TIM | minimize | 3316 | 1204 | 288 | 43 | 447 | 45 | 501 | 545 |

1TIM prepare also created a separate PDBFixer context before the protonation
pass (median 26 ms). First-use costs varied substantially: the first 1UBQ
H context in `baseline.log` took 972 ms, versus 24–380 ms across b/c/d.
These are small samples with changing host load and runtime caches.

## Reuse and rejected changes

Both fixtures require stripping and rebuilding protein hydrogens for
protonation variants (1 and 17 respectively). OpenMM 8.5.2 builds an H
placement system with `CutoffNonPeriodic`, `rigidWater=False` and zero mass
for existing atoms, then runs its own 50-iteration minimization. The final
simulation needs different masses, restraints, chirality wall and integrator.
Its context already serves both phases with an in-place restraint update.
Sharing the H context or skipping the variant rebuild would violate these
requirements. No cross-request system or context cache was introduced.

In a separate prepare-only control (`platform.log`), the harness passed
`platform=CPU` only to `addHydrogens` (11 default CPU threads). After one
warm-up per platform and fixture, three pairs alternated order, CPU first
in pairs 1 and 3. Median milliseconds:

| Input | OpenCL H context | CPU H context | OpenCL Add H | CPU Add H |
|---|---:|---:|---:|---:|
| 1UBQ | 23.6 | 4.4 | 238 | 159 |
| 1TIM | 38.6 | 19.9 | 1036 | 1199 |

CPU reduced construction time in all six pairs but lost on inclusive H time
in two of three 1TIM pairs and one 1UBQ pair. Reloaded atom identities agreed
and chirality checks passed. Hydrogen coordinates differed at PDB precision
for 439–447 atoms on 1UBQ and 3,625–3,706 on 1TIM. These comparisons do
not isolate platform effects from run-to-run numerical variation. There is
insufficient evidence for a platform override or size threshold. No end-to-end
speedup is claimed; solvent, heterogeneous inputs and other hosts were untested.

A separate experiment tried `native_nm_snapshot` for Cα scans on the reloaded
prepared files. Serialized forces and findings matched. Copying all coordinates
for a sparse scan cost more than per-atom reads: on 1TIM guard construction
went from 6.29 to 6.95 ms and detection from 5.98 to 6.70 ms. 1UBQ also
regressed. These are medians of 16 alternating pairs, three calls per sample
(`pairs.txt`, baseline scan bodies with the same coordinate accessor).
The experiment was reverted.
