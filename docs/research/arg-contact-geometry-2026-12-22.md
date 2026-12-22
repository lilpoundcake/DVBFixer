# ARG contact direction, crystal neighbors and torsion coverage

Adding fixed crystallographic protein oxygens to hydrogen-bond matching
recovered one full hit (1GVP) on the [historical 34 masks](arg-selection-losses-2026-12-22.md).
The same change worsened 1A19 by 2.317 Å. Keep this option experimental.
The strongest coverage loss in the ten-start pool occurred at χ3.

## What was held fixed

For each masked source, take the first ten sterically ranked, initially
crystal-clear starts. Keep 77 failures and score 263 passing poses. The
donor run repeated all 340 fits and verified the complete trace digests;
the other experiments used the matching archived fits. No gap building,
new H preparation, fitting of weights or changes to coordinates. Freeze
scores and winners before joining the [archived analytical-H results](shortlist-all-2026-12-22.csv)
by source digest, candidate index and staged PDB digest.

The control maximizes refined radial score minus four times the final
objective plus twice the maximum number of one-to-one H/O matches. Ties
follow original start order. Analytical H are built on rounded ARG heavy
coordinates. Eligible edges require N···O 2.6–3.5 Å, H···O 1.6–2.5 Å and
N–H···O ≥135°. Acceptors are canonical protein backbone O and the selected
ASP/GLU and ASN/GLN side-chain oxygens at unit occupancy and blank altloc.
No OXT, water or ligand acceptors enter this bonus.

All variants returned 34 broad passes and 31 quality passes (broad,
target H geometry and zero expanded local severe nuclear Probe contacts).
Full additionally requires direct six-atom RMSD ≤1 Å, allowing NH1/NH2
exchange. Report exact names separately. These thresholds and existing
self-inclusive crystal clash checks were unchanged.

| Ten-start rule | Changed winners | Full | Median symmetric / exact Å | Full excluding two related groups |
|---|---:|---:|---:|---:|
| Control | 0 | 12 | 1.217 / 1.526 | 9/25 |
| H···O–C ≥90° | 0 | 12 | 1.217 / 1.526 | 9/25 |
| H···O–C cosine weight | 0 | 12 | 1.217 / 1.526 | 9/25 |
| Linear N–H···O weight | 3 | 9 | 1.405 / 1.624 | 7/25 |
| Per-mask attenuation control | 3 | 9 | 1.405 / 1.624 | 7/25 |
| Include crystal acceptors | 3 | 13 | 1.161 / 1.508 | 10/25 |

### Acceptor and donor controls

[Acceptor plan](arg-acceptor-plan-2026-12-22.json) · [Scores](arg-acceptor-choices-2026-12-22.csv) ·
[Selections](arg-acceptor-results-2026-12-22.csv) · [Panels](arg-acceptor-summary-2026-12-22.csv)

Resolve each carbon from the same exact residue (O→C, OD→CG, OE→CD).
All eligible edges had a parent. The primary acceptor gate removed 2 of
50 edges, reducing total matches from 45 to 44. The separate soft arm
weighted the original edges by max(0, cos(θ−120°)) for θ = H···O–C,
without the hard gate. Maximum summed weight across fits was 42.064.
Neither variant changed a winner. There were few informative edges.

[Donor plan](arg-donor-angle-plan-2026-12-22.json) · [Scores](arg-donor-angle-choices-2026-12-22.csv) ·
[Selections](arg-donor-angle-results-2026-12-22.csv)

The donor rule weights valid edges by (φ−135°)/45° for φ = N–H···O.
Both soft rules maximize total floating-point weight independently.
Donor weighting retained 45 positive assignments but reduced total
weight to 12.498. For the scale control multiply each binary count by
the ratio of summed weighted to summed binary counts over the passing
poses of that mask (one for zero contacts). This preserves the total
bonus per mask without favoring more linear edges within it.

Both rules picked identical poses, losing 1ALB, 1TIG and 1HEL and gaining
none. Full hits by panel fell from 3/18, 4/10, 5/6 to 1/18, 3/10, 5/6.
Attenuation alone reproduced these changes. This leaves directionality
at constant overall strength unresolved. Independent recomputation of
both angle experiments reproduced all winners and scores within 2 × 10⁻¹⁴.

## Crystal-contact experiment

[Plan](arg-image-contacts-plan-2026-12-22.json) · [Scores](arg-image-contacts-choices-2026-12-22.csv) ·
[Selections](arg-image-contacts-results-2026-12-22.csv)

This follow-up extends only the acceptor list. Require a real X-ray cell
and verified SCALE frame. Enumerate fixed nonidentity protein oxygen
images including copies of the target backbone O, out to the furthest
candidate donor N from CB plus 3.500001 Å. Reject coincident local
acceptors. Use a single maximum matching over the combined list so a
donor H cannot earn both an asymmetric-unit and a crystal bonus.
The earlier [radial image test](arg-selection-2026-12-22.md) changed a
different score. The downstream Probe audit still excludes crystal copies.

Independent Gemmi enumeration and exhaustive matching agreed for all
263 poses. There were 165 image oxygens across 26 masks. Matching
increased for 19 poses in ten masks (45 → 66 total). Three winners changed:

| Mask | Control → augmented symmetric Å | Interpretation |
|---|---:|---|
| 1GVP | 4.327 → 0.811 | One new full hit, also exact-name close |
| 1RFB | 3.655 → 2.582 | Closer, still outside 1 Å |
| 1A19 | 2.504 → 4.822 | Regression in the flagged transfer group |

A separate check using deposited symmetry records located the 1GVP
acceptor at A/LEU60 O translated by −27.920 Å along Y. Two analytical
H compete for that oxygen (N–H···O 138.73° and 140.52°). For 1A19
the oxygen is A/TYR47 O translated by +36.000 Å along Z. One edge
has H···O–C 51.61°, but the alternative at 110.02° survives the 90°
gate. Both cases earn one extra match. The gate alone cannot distinguish
the gain from the regression.

### Post hoc budget check

[Plan](arg-image-budgets-plan-2026-12-22.json) · [Scores](arg-image-budgets-choices-2026-12-22.csv) ·
[Selections](arg-image-budgets-results-2026-12-22.csv) · [Panels](arg-image-budgets-summary-2026-12-22.csv)

Use the larger radius covering the 15-start pool, scoring 366 passing
poses once. All 263 overlaps matched on digests, counts, scores and
ten-start decisions. Full hits at five, ten and fifteen starts went
10→11, 12→13 and 13→14 respectively. Only 1GVP gained at each budget;
these are three uses of the same observation. At 15 starts 1A32 also
improved from 4.978 to 2.030 Å. The 1A19 regression remained. No quality
or full hits were lost. The later six reached 6/6; the development and
transfer full counts stayed unchanged at each budget.

## Torsion audit

[Protocol](arg-chi-protocol-2026-12-22.md) · [Winners](arg-chi-winners-2026-12-22.csv) ·
[Summary](arg-chi-summary-2026-12-22.csv) · [No close pose](arg-chi-no_close_10-2026-12-22.csv) ·
[All passing fits](arg-chi-poses-2026-12-22.csv) · [Coverage](arg-chi-coverage-2026-12-22.csv)

Use the original [frozen budget winners](arg-budget-choices-2026-12-22.csv).
Each prefix requires every successive torsion along N–CA–CB–CG–CD–NE–CZ
to have circular error ≤40°. Coverage requires a **single** passing pose
meeting the whole prefix. The all-pose coverage analysis followed the
winner audit. Reference coordinates were used for evaluation only.

| Panel | χ1 | χ1–2 | χ1–3 | χ1–4 |
|---|---:|---:|---:|---:|
| Available in ten starts | 32 | 32 | 24 | 19 |
| Selected at ten | 26 | 22 | 17 | 13 |
| Selected at fifteen | 26 | 22 | 18 | 14 |
| Selected at forty or all clear | 25 | 21 | 17 | 12 |
| Available in ten, 17 masks without close heavy pose | 15 | 15 | 8 | 4 |

Independent Biopython dihedrals agreed within 2 × 10⁻¹⁰ degrees for all
1,052 errors. Among the 17 masks without a close heavy pose, the first
winner error occurred at χ1/2/3/4 in 7/2/4/2 masks. Two passed all angles:
1IGM (1.057 Å) and 2I1B (1.006 Å). Conversely 1B8E and 1KEX were close
by RMSD but missed an angle. The two metrics are not interchangeable.
Testing additional distal conformations while retaining early-angle
diversity is a future hypothesis; the data do not establish its benefit.

## Literature and scope

* [Krivov et al., SCWRL4](https://doi.org/10.1002/prot.22488), Table I and
  Figure 7, motivate cumulative χ accuracy and separate crystal controls.
  Their whole-side-chain repacking benchmark and residue selection differ
  from fixed-neighbor reconstruction here.
* [Jacobson et al.](https://doi.org/10.1016/S0022-2836%2802%2900470-9)
  studied packing effects on side-chain conformations. Agreement with a
  crystal structure need not indicate the preferred solution conformation.
* [Donald et al.](https://doi.org/10.1002/prot.22927) describe distinct
  salt-bridge geometries. [O’Meara et al.](https://doi.org/10.1021/ct500864r)
  combine directional hydrogen bonding with electrostatics. The angular
  weights here are heuristic diagnostics, not calibrated potentials.

Repeated historical inputs, related structures, assumed acceptor states
and a single additional hit preclude qualification. No density maps,
licensed rotamer tables or reserved deposits were used. No public changes.

## Reproduction

Use the [single-thread environment](ten-cost-2026-12-22.md#reproduction)
and retained historical inputs. Run `python -m scripts.MODULE NEW_ROOT`
then repeat with the printed seal as the last argument for `arg_acceptor`,
`arg_donor_angle`, `arg_image_contacts` and `arg_image_budgets`. The latter
expects the linked ten-start choices at `tmp/arg-image-contacts-01/choices.csv`.
For `python -m scripts.arg_chi_audit` place the linked protocol at
`tmp/arg-chi-01/protocol.md` in an otherwise fresh directory. Run
`python -m scripts.arg_chi_coverage NEW_ROOT` for coverage. Tracked replay
tests verify the selections and readbacks without the private structures.
