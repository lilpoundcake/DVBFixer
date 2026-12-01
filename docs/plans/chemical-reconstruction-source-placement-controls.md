# Source-bound aromatic placement: synthetic controls

The [implementation scope](chemical-reconstruction-source-placement-implementation.md)
was committed at `5256d95`. These controls use synthetic source bytes, exact
masked observations and scalar chemical authority. The held-out witness returned
by the test fixture is discarded. None of the eight reviewed PDB cells was used.

| Synthetic mask | Intrinsic labels admitted / declared | Placement accepted | Returned, rejected | Not attempted | Selected (intrinsic label index, placement index) |
|---|---:|---:|---:|---:|---|
| PHE ring + CB | 2/2 | 7 | 9 | 0 | (1, 0) |
| TYR ring + CB + OH | 2/2 | 3 | 13 | 0 | (1, 2) |
| TRP fused ring + CB | 2/6 | 8 | 8 | 32 | (3, 3) |

The TRP denominator includes all eight pose labels for each of four unsupported
intrinsic labels. The 48 attempted starts were independently read back, with
constructor-free coordinate transport, source geometry/global-L, raw/rounded
face and cube checks and objective-based selection. All 48 initializers also
replayed without placement optimization. SciPy's reported iteration count can
exceed the number of callback checkpoints; both counts are retained.

Retained local evidence: `tmp/chemical-reconstruction-cycle-solver-v1/source-placement-controls-01/`.
Placement completion manifest SHA-256:

- PHE: `034a145e87d5a3e07922a624ba56811958112dbc6599ae022f094b27b5192b63`
- TYR: `ddbf5e8fa9e729ba6caa1afaf5ceb13e110fc1209f366295ac6416531d990d03`
- TRP: `008f0b8d984a8ee9a35b83f6fdb695d8a3d3ae55d7033d02add82c175472ee68`

Private entry points: `cycle_source_intrinsic.run_source_intrinsic`,
`cycle_source_placement.run_source_placement`,
`cycle_source_placement_readback.read_source_placement`, and
`cycle_source_placement.replay_source_seeds` in `src/dvbfixer/chemical_reconstruction/`.
The general-purpose source solver is not exposed by the CLI. This evidence
establishes neither held-out accuracy nor an improvement over either comparator.

Before any PDB trial: obtain the separate execution decision, then pin code,
runtime, test results, eight input bindings and comparator evidence. Keep all
eight denominators and original masks. Record intrinsic refusals, placement
returns and final independent audit outcomes separately; only score coordinates
after selection has completed.
