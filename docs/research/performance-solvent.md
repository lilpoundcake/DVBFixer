# Explicit-solvent minimization: 1UBQ on Apple M3 Pro

On 2026-12-24, one full CPU run of `cceae94` exited 0 in **61.92 s**.
The two minimization phases took **57.99 s (93.8% of CLI time)**.
Building the water box took 1.27 s. The phases include interactions with
solvent; the box construction time alone cannot estimate the cost of switching
from vacuum to explicit solvent. This single run establishes a baseline only.

## Reproduction

From a fresh `git archive cceae94 src pyproject.toml tests/fixtures/protein_context/1UBQ.pdb`
extraction, with Python 3.12.13 and OpenMM 8.5.2 in `dvbfixer`:

```sh
micromamba run -n dvbfixer env PYTHONPATH="$PWD/src" OPENMM_CPU_THREADS=3 \
  OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=1 python -u -c \
  'from dvbfixer.cli import main; raise SystemExit(main())' \
  minimize tests/fixtures/protein_context/1UBQ.pdb --platform CPU \
  -o solvated-min.pdb --timings-json timings.json -v
```

The host had 18 GiB RAM and 11 physical cores. The supervising Python process
allowed 600 s and measured the CLI subprocess from launch to exit, excluding
micromamba startup. CPU time was 139.64 s user and 5.04 s system; peak RSS
was 185.3 MiB. The CLI timer reported 61.794 s. Exclusive times:

| Stage | Seconds |
|---|---:|
| Hydrogen addition | 1.041 |
| Solvent addition | 1.271 |
| System creation | 0.210 |
| Context creation | 0.023 |
| Phase 1 | 36.582 |
| Phase 2 | 21.408 |
| Other work including imports and output | 1.259 |

## Run and readback

The CLI removed 58 crystallographic waters, added hydrogens, repaired two
ARG72 hydrogen positions and built a TIP3P box with default 1.0 nm padding.
It used Amber ff19SB and PME. Both phases ran with the default 1,000-iteration
cap each; actual iteration counts and convergence were not reported.

With no `.dat`, the log counted 5,944 strongly restrained, zero weakly
restrained and 11,313 free atoms (17,257 total). The strong count includes
temporary water oxygens: `build_restraint_force` groups solvent with protein
for this decision. Phase 2 reduced restraint strengths tenfold. Potential
energies before minimization, after phase 1 and after phase 2 were
−120,412.07, −235,468.94 and −251,579.15 kJ/mol respectively. The restraint
change affects comparisons across phases.

The chirality guard protected 70 centres. Reopening the exported PDB with
OpenMM confirmed 1,231 atoms, exactly chain A residues 1–76, finite coordinates
and a passing `assert_all_l` check. Temporary solvent was removed on export.

Local evidence: `tmp/perf3-solvent/{run.json,run.log,timings.json,readback.json,solvated-min.pdb}`.
Input SHA-256: `d4a6812d8951cf6594e6a0763f089e35f5a80b62acb3c117b2c5565228a7b161`.
Output SHA-256: `1cba1c3b529d7a39555c0f0e22807eff2212a286192e5808d36c9c911699ceaa`.
Hydrogen placement was unseeded; the output digest identifies this run only.
