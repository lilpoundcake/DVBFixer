# Aromatic pool union, phenyl symmetry and TRP χ1 results

[Protocol](chemical-reconstruction-aromatic-pool-union.md) `c2ccda5`.
Frozen old-only and geometric-only decisions reproduced before scoring. The
union used unchanged accepted final coordinates and the same selector.

| Target | Old only | Geometric only | Union | Union chose | PHE symmetry minimum, same union pose |
|---|---:|---:|---:|---|---:|
| 1PGB A/PHE30 | — | 1.900 | 1.900 | geometric | 1.386 |
| 1CSP A/PHE9 | 5.399 | 0.891 | 0.891 | geometric | 0.891 |
| 1R69 A/PHE44 | 0.294 | 1.845 | 0.294 | old | 0.294 |
| 1PGB A/TRP43 | 5.977 | 1.116 | 1.116 | geometric | — |
| 1CSP A/TRP8 | 2.854 | 5.202 | 5.202 | geometric | — |
| 1R69 A/TRP58 | 2.156 | 0.494 | 0.494 | geometric | — |
| Separate control: 1AKI A/PHE3 | 5.299 | 2.246 | 2.246 | geometric | 1.492 |

Units: Å. Primary RMSD is fixed-frame, exact name, after PDB rounding. No
geometric winner was displaced by a less accurate old pose. On 1R69 PHE44
the secondary symmetry minimum of the *geometric-only winner* was 0.471 Å,
versus 1.845 Å exact name; the old pose still wins (0.294 Å) by either measure.
Keeping both pools cannot recover 1CSP TRP8 under the existing selector.

**Separate research-only TRP test.** Both predeclared full sources, 1A3N and
1DQJ, failed admission (`explicit-altloc-selection-required`) before pool
construction. Thus 0/2 prospective sites were scored; neither absence nor
improvement of a prospective prior effect is established. No substitute,
cropping or implicit alternate-conformer selection. On the diagnostic 1CSP
TRP8 and on separate post hoc archived controls 1PGB TRP43 and 1R69 TRP58,
the backbone-conditioned χ1 family-first selector, overlap-only and frozen
selectors chose the very same labels (RMSDs 5.202, 1.116, 0.494 Å respectively).
No rotamer table or pose data from the installed library is distributed.

Evidence in `tmp/chemical-reconstruction-cycle-solver-v1/`, completion pins:

- `aromatic-union-01`: `ef10493cb12ddd441675ea09db6a1f0a1e7313199d9bf0729c64c08ee78ef3ae`
- `aromatic-trp-chi1-01`: `55982b40482bd2a8900dbc59aee9e2895bbfc2e8f7efd43d60fa1cf72f3f9675`
- `aromatic-trp-chi1-retained-01`: `5e2aa44fc0ace2f670aac23bd6e332ddfa9b493c0ada890fadf593820a89afca`
