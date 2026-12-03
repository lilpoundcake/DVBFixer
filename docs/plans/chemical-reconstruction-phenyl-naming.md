# Prospective naming of generated phenyl ring sides

Select one geometry using the existing expanded distal-axis axial pool and
overlap+χ ranking. Then, on the raw selected pose only, keep names when
CA–CB–CG–CD1 lies in [−90°,90°). Otherwise jointly swap CD1/CD2 and CE1/CE2
only when CA–CB–CG–CD2 is in that interval. Keep and flag original names
if neither is in range. No angular tolerance, no refitting, no reference in
selection or naming. Restrict to PHE/TYR with all four atoms generated.
Recheck raw and rounded named geometry; a failed check has no named score.
Freeze all labels, decisions and resulting coordinates before measuring
exact-name fixed-frame rounded RMSD against **unchanged** deposited names.

All first interior PHE/TYR sites in the first chain of ten new full RCSB PDB
entries were screened before generating coordinates. Ten of twenty passed:
1ROP PHE14/TYR49, 2RN2 PHE8/TYR22, 1RIS PHE60/TYR4, 1RBP PHE9/TYR25 and
1UBI PHE4/TYR59. 1FKB/1CYO/1PLC had altlocs; 1YCC/1HRC had unresolved
connection chemistry. Keep all exclusions and empty pools; no replacements.
1UBI is a separate ubiquitin structure, not an independent fold relative to
previous 1UBQ studies. The preflight ledger is pinned in the private runner.

## Result (frozen revision `4d2836b`)

Both arms scored all 10 enrolled sites (10/20 screened). All seven
exchanges improved strict exact-name RMSD; three unchanged assignments
scored identically. No geometry refusal after exchange. Median RMSD fell
from 2.161 to 0.122 Å without changing the selected coordinates:

| Site | Original names | Convention |
|---|---:|---:|
| 1ROP PHE14 | 2.402 | 0.044 |
| 1ROP TYR49 | 0.265 | 0.265 |
| 2RN2 PHE8 | 2.401 | 0.140 |
| 2RN2 TYR22 | 2.128 | 0.306 |
| 1RIS PHE60 | 2.367 | 0.261 |
| 1RIS TYR4 | 2.155 | 0.086 |
| 1RBP PHE9 | 2.166 | 2.166 |
| 1RBP TYR25 | 2.144 | 0.050 |
| 1UBI PHE4 | 2.401 | 0.018 |
| 1UBI TYR59 | 0.105 | 0.105 |

Retrospective exception: the convention retained 1RBP PHE9 at χ2 −72.4°;
the deposited assignment has +158.5°. Even exchanging sides after the fact
on this same pose would leave 1.003 Å error. Naming alone cannot recover
either arbitrary deposited labels or an incorrectly oriented plane.
Constructor-free readback verified all ten pose choices, coordinate-preserving
assignments, raw/rounded geometry and both scores. This study covers one
distal mask on five structures, not qualification for a public naming policy.
`phenyl-naming-01/complete.json` SHA-256:
`c403eca4a2f69e296c5dea7b0f10b10cc016c7a6bf4b5ac416c540522771416e`.
