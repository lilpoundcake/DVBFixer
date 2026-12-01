# Aromatic ranking on fixed accepted pools

The [protocol](chemical-reconstruction-aromatic-ranking-protocol.md) was
committed at `fa1a8c3`, before execution. Runner: `316e450`. Each pair of
selectors saw the same poses. Decisions were saved before measuring exact-name,
fixed-frame held-out heavy-atom RMSD after rounding. No weights or thresholds
were adjusted.

| Target | Accepted poses | Least squares (Å) | Overlap + χ (Å) |
|---|---:|---:|---:|
| 1TIM A/PHE6 | 4 | 5.615 | 1.497 |
| 1TIM A/TYR47 | 0 | — | — |
| 1TIM A/TRP12 | 8 | 6.326 | 0.939 |
| 1CRN A/PHE13 | 3 | 4.703 | 2.768 |
| 1CRN A/TYR29 | 0 | — | — |
| 2CI2 I/PHE69 | 5 | 5.021 | 2.002 |
| 2CI2 I/TYR61 | 1 | 3.394 | 3.394 |
| 2CI2 I/TRP24 (retrospective readback only) | 5 | 4.739 | 4.529 |
| **Prospective: 1AKI A/PHE3** | 2 | 5.125 | 5.299 |
| **Prospective: 1AKI A/TYR20** | 0 | — | — |
| **Prospective: 1AKI A/TRP28** | 3 | 5.321 | 2.334 |

On the original five scored masks, four improved, one had only one admissible
choice, and median RMSD fell from 5.021 to 2.002 Å. Reranking cannot change the
original 5/8 coverage. The separate 2CI2 TRP24 readback is not a sixth frozen
success. The lysozyme test used all three declared masks, with one improvement,
one worsening and one empty pool (all 16 TYR starts failed to converge). Both
PHE3 poses were over 5 Å from the reference. This validates execution on new
sites but does not establish a general accuracy improvement.

**Attribution:** a post hoc comparison of the saved score components found that
minimizing steric overlap alone makes exactly the same choices in every
nonempty pool. These results do not demonstrate an independent benefit from
the two torsion terms. For 1AKI TRP28 the selected overlap sum changed from
88.17 to 7.91 Å²; for PHE3 it changed only from 46.23 to 46.07 Å².

Local evidence under `tmp/chemical-reconstruction-cycle-solver-v1/`:
`aromatic-ranking-historical-01/complete.json`
(`740024a0cbac81e5779e79e9741d4754a7a5f0c53ef00227ee06f91b54e22718`)
and `aromatic-ranking-lysozyme-01/complete.json`
(`20c05fe0d22ce5a3f6a76ab70cfca9febf0c37af068e1c08971b5808c809431a`).

## Separate TYR initializer control

| Target | Original starts passing all raw and rounded audits | New starts passing all raw and rounded audits |
|---|---:|---:|
| 1TIM A/TYR47 | 0/16 | 12/16 |
| 1CRN A/TYR29 | 0/16 | 12/16 |

All 32 geometric starts passed the bond, angle, declared-constraint and global
L checks in both precisions. The only remaining refusals, four per cell, were
separations below 0.7 Å. None of the 32 original starts passed all local terms;
16 also failed global L. The denominator counts labelled starts, not independent
structures. No pose optimization, selection or native scoring was performed
in this arm. This establishes that admissible starts exist at both sites;
it does not revise either historical solver nonselection.

Evidence: `aromatic-tyr-seeds-01/complete.json`
(`9475f8b6499198e53cb57625725b820bc357d0deac97548bb1450cf3694258cd`).
The next informative test is to run the unchanged solver from these starts,
retaining unsuccessful returns and comparing final geometry and held-out RMSD
under a predeclared selection rule.
