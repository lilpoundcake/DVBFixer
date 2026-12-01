# Eight-cell aromatic placement comparison

Sealed runner `0fe4a79`, solver `df9b0f3`; 488 focused tests passed before
execution. All eight retrospective masks were attempted once, without tuning,
restarts or replacement cells. Historical comparator results were reused.
Five source selections passed raw and rounded audits and completed independent
readback. Two placements had no converged solver return. One cell failed final
readback. All eight remain in the denominator.

Exact-name, fixed-frame held-out heavy-atom RMSD (Å) after PDB rounding:

| Target | Source placement | Prior in-house | Seeded PDBFixer |
|---|---:|---:|---:|
| 1TIM A/PHE6 | 5.615 | 4.059 | 2.373 |
| 1TIM A/TYR47 | no selection | 1.539 | 1.356 |
| 1TIM A/TRP12 | 6.326 | 2.486 | 5.744 |
| 1CRN A/PHE13 | 4.703 | 4.519 | 1.500 |
| 1CRN A/TYR29 | no selection | 5.522 | 5.566 |
| 2CI2 I/PHE69 | 5.021 | 1.057 | 4.464 |
| 2CI2 I/TYR61 | 3.394 | 5.685 | 5.503 |
| 2CI2 I/TRP24 | readback failed | 3.050 | 7.086 |

On the **same five** scored masks, median RMSD was 5.021 Å for source placement,
4.059 Å for the prior method and 4.464 Å for PDBFixer. Source placement was
closer to the held-out coordinates than either comparator only on 2CI2 TYR61.
On the common geometry check, the prior method passed raw and rounded on 8/8;
PDBFixer passed raw on 3/8 and rounded on 2/8. Its RMSDs are shown even for
geometry failures. Source placement passed both on its five selected outputs.
Valid local geometry did not establish the correct sidechain orientation.

Both TYR nonselections had 16 attempted placements and zero successful solver
returns. This does not establish infeasibility. On 2CI2 TRP24 the solver wrote
all label records, but the writer squared residuals using `**2` and readback
used `r*r`. For two records the resulting objective sums differed by
5.55e-17; exact readback refused the run before manifest publication. This was
an evidence consistency failure, not an intrinsic ring or geometry diagnosis.
No after-the-fact selection, score, or numerical retry was substituted.

Local evidence: `tmp/chemical-reconstruction-cycle-solver-v1/aromatic-comparison-01/`.
SHA-256: snapshot `7677696f6b2cffd4c9b3805d3a4d23195f856b3ee5054486387e083ea36e7d97`,
results `a2e7a6a6fc8a800c24c85cb831abb62583290c36b62e35ed20a937e0a01b69b8`,
completion `e850cf713c2cfc013d926985d96893ea44c19b3126eeeae0d5f574a093ac428b`.
