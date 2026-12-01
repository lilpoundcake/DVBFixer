# TYR geometric-start solve: results (2026-12-02)

[Predeclared protocol](chemical-reconstruction-tyr-geometric-solve.md).

All 32 geometric starts converged and passed the independent raw and rounded
final geometry, global-L and transport audits. On each site 12/16 started
valid and remained valid; the four initially overlapping starts also finished
valid. The original initializer produced zero converged returns on each site.

Exact-name, fixed-frame RMSD (Å) after PDB rounding:

| Target | Primary selected label | Same start | Final overlap + χ choice | Final least-squares choice | Prior in-house | Seeded PDBFixer |
|---|---|---:|---:|---:|---:|---:|
| 1CRN A/TYR29 | 00-2 | 0.57470 | 0.57465 | 5.42668 | 5.52213 | 5.56612 |
| 1TIM A/TYR47 | 00-4 | 1.77989 | 1.77951 | 1.64840 | 1.53886 | 1.35642* |

*The PDBFixer output on 1TIM failed the rounded common geometry check.
The prior in-house outputs and the 1CRN PDBFixer output passed it.
On both sites the primary selected start's rounded RMSD changed by less
than 0.001 Å during the solve. The new initialization restored convergence;
the large accuracy improvement on 1CRN came from a pose already present
at initialization and its subsequent selection. Neither selector beat the
prior method on 1TIM. These were two known failures, not an independent
accuracy benchmark.

Evidence: `tmp/chemical-reconstruction-cycle-solver-v1/aromatic-tyr-geometric-solve-01/`
(`complete.json` SHA-256 `b66536b3059262898638e822fd14ec514e0c9e110a68ab7a9be996dd94745b90`).
