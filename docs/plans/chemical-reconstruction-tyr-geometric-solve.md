# Paired TYR optimization from retained geometric starts

Baseline `bb46a75`. Enroll exactly 1TIM A/TYR47 and 1CRN A/TYR29, two raw
intrinsic bodies and eight labels per body. Reopen every geometric start from
the sealed `aromatic-tyr-seeds-01` manifest (SHA-256
`9475f8b6499198e53cb57625725b820bc357d0deac97548bb1450cf3694258cd`).
Use its unrounded parameters; include all eight starts with severe overlaps
across the two cells. Keep observations, full context, bounds, objective,
constraints, options, call limits, independent chemistry/transport/rounding
acceptance and nonselection behavior identical to the historical S1 arm.
One placement solve per eligible start, no retries, fallback, reference-based
choice, newly sampled intrinsic body or changes to released behavior.

Among accepted final poses the primary selector is the frozen overlap + chi
score (`fa1a8c3`); report original least-squares choice as a secondary control.
Lock both decisions across both cells before extracting held-out exact-name
fixed-frame RMSD. Report initial vs final raw/rounded geometry and solver
success separately; track each label. Compare each selected final RMSD to
that same label's geometrical start and to the retained in-house/PDBFixer
comparators. The historical original starts had no selected final pose.
No native score for an unselected cell. This follow-up on known failures
does not revise the eight-cell cohort or qualify a general TYR method.
