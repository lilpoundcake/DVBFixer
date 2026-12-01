# TYR transfer: paired results

Runner `5180763`; [predeclared sites, methods and denominators](chemical-reconstruction-tyr-transfer.md).
Each entry gives **rounded fixed-frame heavy-atom RMSD (Å) / count of
admissible poses**. Start and final pools were ranked separately, with the
same frozen rule. Counts are labels out of 16 for an admitted site.

| Target | Old start | Old final | Geometric start | Geometric final |
|---|---:|---:|---:|---:|
| 1UBQ A/TYR59 | — / 0 | 3.35185 / 1 | 1.71692 / 16 | 1.71675 / 16 |
| 1PGB A/TYR3 | — / 0 | 3.26674 / 2 | 0.51424 / 8 | 0.51371 / 16 |
| 1BTA A/TYR29 | not admitted | not admitted | not admitted | not admitted |
| Separate known-failure control: 1AKI A/TYR20 | — / 0 | — / 0 | 0.76692 / 8 | 0.76632 / 15 |

1BTA was refused before either arm: its target has deposited hydrogens, which
the current heavy-atom reconstruction admission does not support. No hydrogens
were stripped and no replacement was enrolled. Independent residue coverage
was **0/3, 2/3, 2/3, 2/3** in column order. Thus the geometric initializer
improved accuracy on both matched new sites, but not final residue coverage
over the optimized old initializer. The 1AKI control separately recovered a
previous nonselection.

Optimization increased the number of admissible geometric poses on 1PGB and
1AKI, but improved the independently selected result by less than 0.001 Å at
each scored site. On 1PGB the chosen label changed. These two matched new sites
and one known failure do not establish that optimization is generally dispensable.

Retained snapshot, original decisions, selected coordinates and scores:
`tmp/chemical-reconstruction-cycle-solver-v1/tyr-transfer-01/`.
Completion SHA-256 `5e84270f55c1559066da4e96b1089f926bf03edcf06d2c4f2a94e18ac8bb674c`.
