# CG and CD1 fixed: generated-only planar fit

Enroll all twelve sites of the [one-anchor experiment](chemical-reconstruction-observed-cg.md).
Before reference scoring, freeze the source pins, exact masks (PHE 4, TYR 5,
TRP 7 generated atoms), the earlier CG-only comparator labels and all decisions.
Keep every observed coordinate, including CB, CG and CD1. No retries.

Use each authenticated, qualified CB-study intrinsic branch as a named planar
template. Align its CG→CD1 direction to the observed edge, replace its edge
length by the measured length and fit **only missing coordinates** in 2D
by unweighted least squares over all template pair distances, with both
anchors removed from the variable vector. Include the outward TYR OH in the
fit. The fixed edge's residual is constant. One TRF solve per branch, 200
evaluations maximum, tolerances 1e−10. Embed both plane orientations in the
observed CB/CG/CD1 plane. Accept only solver successes passing existing raw
and rounded source geometry, chirality, separation, plane, frame bounds and
exact-contact named embedding checks. Rank eligible poses by unchanged
overlap+χ with objective, movement and label tie breaks. This is a private
single-edge adapter, not general admission for partially observed rings.

Retain nonselections. Compare exact-name rounded RMSD to the prior selected
CG-only pose on identical distal atoms, excluding both observed ring atoms.
Use held-out positions only after all twelve decisions are locked.
