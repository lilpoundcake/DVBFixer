# ARG torsion scores and local restraint strength

Keep the ten-start control. An empirical rotamer term lost a full hit;
a simple threefold penalty left all winners unchanged. Softer refinement
produced two additional close winners and lost one, including a large
regression on 2CKX. The heavy-hit gain disappears when previously flagged
related groups are excluded.

## Frozen-score experiments

Use the [same 263 passing fits](arg-score-limits-2026-12-22.md) from
34 historical masks, the original score S and earliest start on ties.
Select before joining archived outcomes by source hash, grid index and
staged hash. Full requires broad admission, target H geometry, zero
expanded local severe nuclear Probe contacts and direct six-heavy RMSD
≤1 Å allowing exchange of NH1/NH2. No fresh H preparation for this table.

| Selection | Broad | Quality | Full | Changed winners | Median sym / exact Å on common broad |
|---|---:|---:|---:|---:|---:|
| S | 34 | 31 | 12 | 0 | 1.217 / 1.526 |
| S minus fa_dun | 34 | 31 | 11 | 6 | 1.268 / 1.624 |
| Minimum fa_dun | 34 | 28 | 9 | 17 | 1.507 / 1.755 |
| S minus periodic penalty | 34 | 31 | 12 | 0 | 1.217 / 1.526 |
| Minimum periodic penalty | 33 | 28 | 6 | 19 | 1.959 / 2.060 |

For the last row the matched control medians on 33 are 1.223 / 1.531 Å.
2DYI lost broad admission. All categorical counts use the full denominator.

### Local research-only rotamer comparison

Use the installed PyRosetta 2026.06 single-residue fa_dun energy with
observed φ/ψ and the four refined χ angles, without packing or minimization.
Two independent calculations on different peptide contexts agreed on all
263 energies within 3.2 × 10⁻¹⁴ and all 102 winner identities. Terminal
NH exchange leaves these torsions unchanged. This tests a local energy
term; the coefficient of one is uncalibrated. No licensed tables, derived
energy files, extraction code or production integration are included.

The combined score lost 1TIG and gained nothing. The empirical term alone
recovered 1GVP but lost 1TIG, 1HEL, 2CKX and 1BGF. First full ranks
(control → combined → empirical alone) improved on 1GVP (3→2→1) and
1IHB (8→4→3); 1A32 went 6→4→5. A separate local post hoc sweep over
all convex mixtures of S and negative fa_dun, including ties and both
endpoints, never exceeded 12 full hits. This tests a single common
coefficient on fixed fits. Backbone-dependent generation remains untested
in this experiment.

### Threefold control

[Plan](arg-periodic-plan-2026-12-22.json) · [Scores](arg-periodic-choices-2026-12-22.csv) ·
[Outcomes](arg-periodic-results-2026-12-22.csv)

From the masked N, CA and CB plus rounded proposed atoms, calculate
`sum(1 − cos(3(χ − 60°)))` over χ1–4. This treats −60°, 60° and 180°
equally and ignores correlations. Independent penalties agreed within
5 × 10⁻¹⁵. In the three previously missed cases the earlier competitor
in each [dominance certificate](arg-dominance-2026-12-22.csv) also has
a smaller penalty. Adding this term with any nonnegative weight cannot
recover those cases under the same tie rule.

## Live refinement

Start from the same ten staged inputs per mask. Keep ±25° bounds, H
variables, gates, final rounded objective and ranking unchanged. Alter
only the minimized function. For angular displacements x in radians,
compare an extra `0.25 Σ(1 − cos(3x))` with `+1.125 Σx²` (same curvature
at zero) and `−1.125 Σx²`. The last adjustment reduces the existing
coefficient from about 2.052 to 0.927. It still penalizes displacement.
The [periodic](arg-periodic-fit-protocol-2026-12-22.json) and
[quadratic](arg-curvature-plan-2026-12-22.json) protocols used separate
live controls matched to archived traces. Freeze all selections before
parent readback. Counts here concern heavy atoms only.

| Solver | Passing / 340 | Sym available / selected | Exact available / selected | Changed indices |
|---|---:|---:|---:|---:|
| Original | 263 | 17 / 13 | 2 / 0 | 0 |
| Periodic | 260 | 17 / 13 | 2 / 0 | 0 |
| Stronger quadratic | 261 | 17 / 13 | 2 / 0 | 0 |
| Softer quadratic | 259 | 19 / 14 | 3 / 0 | 5 |

The [periodic run](arg-periodic-fit-results-2026-12-22.csv) introduced
image failures on 1A32 and 1REX and a severe clash on 1LPE. Independent
replay reproduced all 680 input and output hashes. The added gradient
agreed with finite differences within 4.3 × 10⁻¹¹. The stronger quadratic
arm retained one solver failure with an image conflict.

The [softer arm](arg-curvature-results-2026-12-22.csv) gained coverage
on 1IGM, 1WBA and 2I1B and lost it on 1A32. Two winners crossed below
1 Å without changing their start: 1IGM 1.057→0.727 and 2I1B 1.006→0.932.
2CKX changed start and worsened 0.459→2.354. The median paired symmetric
change was −0.012 Å (20 closer, 13 further, one unchanged), yet the
median across winners rose from 1.217 to 1.471 Å; these statistics measure
different things. Exact median rose 1.526→1.684 Å. Omitting both related
groups leaves 10/25 close winners in each arm.

An independent soft replay reproduced all 340 staged digests and
decisions. Evaluating the squared norm with a different summation order
changed the final objective by up to 2.17 × 10⁻⁸; matching the original
dot product reproduced all fields. At a diagnostic 1.01 Å cutoff the
heavy winner counts tie at 14; the primary cutoff remains 1 Å.

## Post hoc H readback of the softer winners

After the heavy comparison, run shared prepare with retained water,
analytical replacement of the eleven generated ARG side-chain H and
Probe 2.18 for **all 34 softer winners**. Compare to the archived ten
control. One identical stage (1BVL) was prepared again here as a repeat;
33 stages differed. No selection changed after H. The
[readbacks](arg-curvature-soft-readback-2026-12-22.csv) confirm 34
publications, unchanged observed coordinates and elements, observed
edges and parent heavy edges, and 34 broad passes. Quality rose 31→32.
Full went 12→14 (+1B8E, 1IGM, 2I1B; −2CKX), with zero exact-name hits.
Panel counts were 3→5/18, 4→5/10 and 5→4/6; excluding both related
groups gave 9→10/25. The two-sided exact paired test on three gains
and one loss gives p=0.625 before considering multiplicity or relatedness.
This is weak evidence. The H runs did not cover all alternative fits.

1B8E was already close (0.768→0.694 Å). Its single severe local
contact, A35 HA to A40 HD3, disappeared. To check sensitivity to
surrounding H, cross the two saved water-excluded Probe inputs, exchanging
only XYZ for the six new heavy atoms and eleven side-chain H. With the
original surroundings the H–H distance changes 1.922→1.951 Å; with the
new surroundings it changes 1.918→1.947 Å. In each pair the original
site alone triggered the severe contact. The gain is near a threshold.
The 2CKX regression and deterioration on the six-mask panel argue against
changing the default research control.

## Reproduction and limits

Use the [single-thread setup](ten-cost-2026-12-22.md#reproduction) and
retained masked inputs. For `scripts.arg_periodic` and `scripts.arg_curvature`
run `python -m MODULE NEW_ROOT` and repeat with the printed seal appended.
For `scripts.arg_periodic_fit` run `plan`, `freeze`, then `report SHA`
in a fresh experiment directory. For the retained quadratic freeze run
`python -m scripts.arg_soft_readback CURVATURE_ROOT NEW_ROOT`.
The private PyRosetta runs require the
separately licensed local environment; public redistribution and production
use remain gated. No changes to public behavior. Repeated historical masks,
related structures and multiple exploratory comparisons limit inference.
The 24 reserved structures remained closed.
