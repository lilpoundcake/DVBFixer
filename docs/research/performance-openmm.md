# OpenMM P0: coordinate reads in prepare and minimize

Baseline `4f45104`, macOS, Python 3.12, OpenMM 8.5.2. Runs used the
`dvbfixer` micromamba environment with `PYTHONPATH=$PWD/src`. The two
tracked `tests/fixtures/protein_context/` inputs ran serially with default
legacy preparation, explicit `.dat` handoff and vacuum minimization.
For each ID, with `d=tmp/perf2-openmm/$id` and `cli` pointing to the
environment's `bin/dvbfixer`, the baseline commands were:

```sh
micromamba run -n dvbfixer env PYTHONPATH=$PWD/src python -m cProfile \
  -o "$d.pre.prof" "$cli" prepare "tests/fixtures/protein_context/$id.pdb" \
  -o "$d.pdb" --dat "$d.dat" --timings
micromamba run -n dvbfixer env PYTHONPATH=$PWD/src python -m cProfile \
  -o "$d.min.prof" "$cli" minimize "$d.pdb" --dat "$d.dat" \
  --no-solvent -o "$d.min.pdb" --timings
```

## Profile and decision

Single profiled CLI runs, seconds from `--timings` (stages are inclusive):

| Input | Prepare | Add H | PROPKA | Reduce | Minimize | Add H again | Phase 1 | Phase 2 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1UBQ | 2.729 | 0.619 | 0.123 | 0.361 | 2.196 | 0.535 | 0.223 | 0.198 |
| 1TIM | 6.611 | 2.085 | 1.561 | 0.525 | 5.850 | 2.036 | 0.766 | 0.290 |

Both inputs had variants requiring hydrogen rebuilding. That work and
the minimizer settings remain unchanged. On 1TIM, cProfile attributed
106/111 ms to hydrogen detection during prepare/minimize and 131 ms to
restraint construction. Both loops repeatedly extracted unit-bearing
positions. They now read a single local `value_in_unit(nanometer)` snapshot
for native nanometer quantities. Other units and individually wrapped
vectors retain their previous conversion paths. Hydrogen detection waits
until the first hydrogen before taking the snapshot. OpenMM can copy the
whole array, so this trades temporary O(atom count) storage for fewer
conversions. No snapshot survives a scan.

## Paired measurements

Median milliseconds per call, 12 pairs with alternating order after one
correctness call per implementation, `timeit` without profiling. The
baseline function bodies came from `git show 4f45104`, executed with the
same module dependencies in one interpreter. Both versions received the
same `PDBFile` reloaded from each baseline prepared PDB. Restraints used
`resolve_new_atom_indices` with `load_dat` and strengths 10 and 1.

| Function | 1UBQ before | After | 1TIM before | After |
|---|---:|---:|---:|---:|
| `build_restraint_force` | 6.65 | 1.72 | 40.33 | 10.11 |
| `detect_misplaced_hydrogens` | 7.07 | 4.86 | 42.18 | 28.43 |

Serialized OpenMM forces matched exactly, including all anchors and
particle indices. Strong/weak/free counts were 602/0/629 and 3740/0/3777.
Ordered hydrogen findings also matched exactly (0 and 2 on these reloaded
files). Both fresh workflows completed after the change with the same
restraint counts and 70/440 protected chirality centers. Focused tests
cover Vec3 and NumPy positions, nanometers and angstroms, mixed restraint
tiers, detection, repair, chirality and bond filtering (35 passed).

These are local function timings. Host load varied, and the fresh CLI
smokes ran without cProfile. No end-to-end speedup or reproducibility of
independently generated hydrogen coordinates is established. Solvated
systems and larger heterogeneous inputs were outside this measurement.
Local logs, profiles and paired samples (`paired.txt`) are under
`tmp/perf2-openmm/`.
