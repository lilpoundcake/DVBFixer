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

## Results (protocol revision `8532ef8`)

All twelve sites returned a selection. Two of four poses at each site
passed both audits; every observed atom remained outside the variable and
output sets. Constructor-free readback checked all 48 pose files, reranked
their pools, remeasured raw/rounded geometry and reproduced the 24 paired
RMSDs from exact identities. Distal RMSD in Å, CG-only → fixed CG/CD1:

| Structure | PHE | TYR | TRP |
|---|---:|---:|---:|
| 1GCS | 0.185 → 0.089 | 1.854 → 0.050 | 0.650 → 0.096 |
| 1HNG | 0.409 → 0.288 | 1.854 → 0.250 | 0.126 → 0.070 |
| 1REI | 0.202 → 0.121 | 1.803 → 0.104 | 0.337 → 0.187 |
| 2CPL | 0.177 → 0.185 | 1.721 → 0.154 | 0.185 → 0.278 |

Ten improved and two worsened. Cohort medians: 0.373 → 0.137 Å. All four
TYRs improved with the named CD1 observation. This is a more informative
mask as well as a different fit: the comparison does not isolate a benefit
from flexibility alone. No general partial-ring qualification.
`aromatic-fixed-edge-01/complete.json` SHA-256:
`db1b9187b9dcda9a201307fc484ab264dc01108868ed8c167ce1a716610f8403`.
