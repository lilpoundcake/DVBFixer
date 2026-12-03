# Does post-selection phenyl naming transfer beyond the distal mask?

Freeze two new masks at all ten admitted PHE/TYR sites in the
[original naming ledger](chemical-reconstruction-phenyl-naming.md), including
the previous non-improving 1RBP PHE9. No substitutions. Hold only CB and CG
of the sidechain fixed in the first arm, and withhold the entire sidechain in
the second. The latter must compute χ2 using generated CB and CG. Use the
published-in-branch geometric starts for each mask, two faces when CG is
known, eight labels when it is missing; no distal anchor, extra rotations
or optimization. Keep all branch refusals and raw/rounded eligibility gates.

Run the unchanged [−90°,90°) rule on the selected raw pose only. Report
strict exact-name rounded RMSD before/after, on the same generated atoms
within each mask. No reference-based tie break. As a sensitivity diagnostic
only, repeat the naming *decision* on the rounded but still originally named
pose. Record every disagreement, even if neither assignment would change any
coordinates. The rounded decision never replaces the raw one. Do not equate
cross-mask RMSDs: generated atom sets and available observations differ.

Both sparse masks returned ten accepted pairs. For fixed-CG exactly one
exchange worsened RMSD (1RIS PHE60, 0.667 → 2.029 Å); for whole exactly
one worsened it (1ROP PHE14, 0.454 → 1.791 Å). The other 18 outputs retained
their names. Raw χ2 in these idealized starts lies at ±90° to numerical
precision. Re-evaluating on rounded coordinates changed the three-way
decision label at five sites per mask; “neither” and “keep” both retain names.

**Separate pool expansion**, freeze before dispatch: same ten sites and both
masks, using each verified parent's raw intrinsic ring. Keep both original
faces and add +30, −30, +60, −60, +90 degree rotations about CB→CG as in the
prior TRP initializer; carry TYR OH with its ring. Require byte-identical
original member files within each superset. Freeze geometry before naming
and apply the identical raw χ2 rule even to near-boundary winners; no new
threshold, fallback, reclassification or score-based rotation. Report paired
effects of sampling (original names) and naming (same expanded pose), and
preserve failures. These are new orientation pools on the same masks and
proteins; do not present this as an independent-protein replication.
