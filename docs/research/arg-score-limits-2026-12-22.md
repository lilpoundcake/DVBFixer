# Limits of reweighting the ten-start ARG score

**The current weights already reach the maximum of 12 full hits on 34
historical masks for the three original terms.** This result assumes fixed
poses, nonnegative coefficients and first-start tie breaking. It does not
bound a different search, new chemistry or a different tie rule.

Use the [frozen decomposition](arg-terms-choices-2026-12-22.csv) of 263
passing poses from 340 attempts. Each candidate has three scores to
maximize: radial, steric (−4 × final objective) and matching (2 × number
of assigned contacts). The original score sums them. Join [archived
analytical-H outcomes](shortlist-all-2026-12-22.csv) by source SHA,
candidate index and staged SHA. Full requires broad admission, target H
geometry, zero expanded local severe nuclear Probe pairs and direct
six-atom RMSD ≤1 Å with NH1/NH2 exchange.

## Why three available hits cannot win

15 masks contain a full hit. Each of the three missed masks has just one
such pose. The table shows an earlier passing competitor and its advantages
in the three scores. Numbers identify grid candidates, not start positions.

| Mask | Full | Earlier competitor | Radial | Steric | Matching |
|---|---:|---:|---:|---:|---:|
| 1A32 | 71 | 26 | +2.097 | +0.807 | 0 |
| 1IHB | 24 | 26 | +0.296 | +0.565 | 0 |
| 1GVP | 23 | 8 | +1.413 | +0.254 | 0 |

Any positive weight on either of the first two terms favors the competitor.
With both weights zero, the competitor wins the tie. Even separate weights
per mask cannot help. This gives an upper bound of 12, attained simultaneously
by the original control. A separate rational simplex calculation agreed.
The [certificates](arg-dominance-2026-12-22.csv) list one sufficient blocker
when found. Absence of such a blocker alone does not establish feasibility.

## Exact sensitivity checks

Solve each candidate's linear inequalities against all competitors, using
exact rational representations of the saved decimal inputs. Equality is
allowed only against later starts. Evaluate every breakpoint separately
and one representative per open interval. Exact boundaries are in the
choices CSVs; displayed decimals are approximate. These retrospective
checks used the same outcomes and do not estimate prospective performance.

* **Radial attenuation** ([plan](arg-envelope-plan-2026-12-22.json),
  [ranges](arg-envelope-choices-2026-12-22.csv),
  [results](arg-envelope-results-2026-12-22.csv)). Multiply radial alone
  by λ from 0 to 1. There are 18 winner changes on 15 masks. Only 1BM8
  crosses the full criterion: 11 hits at and below λ ≈ 0.008768, 12 above.
* **Additional crystal matches** ([plan](arg-crystal-weight-plan-2026-12-22.json),
  [ranges](arg-crystal-weight-choices-2026-12-22.csv),
  [results](arg-crystal-weight-results-2026-12-22.csv)). Add
  `2x × (joint count − original count)` for all x ≥ 0 using the
  [earlier image experiment](arg-contact-geometry-2026-12-22.md).
  Slopes differ by at least two when unequal, so one plus the range of
  intercepts exceeds every positive crossing. The last interval extends
  to infinity. The 1A19 regression (2.504→4.822 Å) begins at x ≈ 0.58999,
  including equality. The 1GVP gain (4.327→0.811 Å) requires x strictly
  above ≈ 0.83335. No common x separates them. Full reaches 13, with
  34 broad and 31 quality passes throughout. At x ≈ 2.233 the new 1A32
  winner still misses at 3.186 Å. 1IHB never changes.

## Donor-angle scale control

[Plan](arg-angle-scale-plan-2026-12-22.json) · [Scores](arg-angle-scale-choices-2026-12-22.csv) ·
[Selections](arg-angle-scale-results-2026-12-22.csv) · [Summary](arg-angle-scale-summary-2026-12-22.json)

Multiply linear donor-angle matching weights by the ratio of summed binary
counts to summed weights within each mask, or across the whole panel
(3.60064). Fall back to binary for zero total weight. This tests the
earlier 12→9 loss under attenuation. Both normalizations restored all 34
control winners, 12 full and 31 quality; median symmetric/exact RMSD
1.217/1.526 Å. Independent replay agreed. Of 34 masks, 16 have no contact,
nine have a single contact-bearing pose and only nine allow redistribution
between poses within the mask. Each normalization reversed just one pair
in the ordering. The test has little power to assess angular specificity.
The pooled factor depends on the historical cohort.

## Replay

Run `python -m scripts.arg_envelope NEW_ROOT` or
`python -m scripts.arg_crystal_weight NEW_ROOT`, then repeat with the
printed seal appended. `python -m scripts.arg_angle_scale` uses a fixed
fresh `tmp/arg-angle-scale-01` and accepts the seal on the second call.
`scripts.arg_dominance` performs the post hoc certificate check. Use
`tests/test_arg_envelope.py` to replay without replacing existing outputs.
No new coordinates, H preparations or PDBFixer comparisons were run.
Related structures and repeated historical evaluation limit generalization.
