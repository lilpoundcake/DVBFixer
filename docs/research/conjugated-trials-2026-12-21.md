# Conjugated side chains: private follow-up

## Transfer protocol

Use the first eligible internal ARG after CB per accepted intact parent.
Keep all failed deposits and unavailable starts in the accounting. This
small convenience sample is separate from the 18 development cases and
the radial training deposits. Report sequence-screen flags separately;
do not infer independence from different accession codes.

Before inspecting any new-panel reference errors, freeze the following:

1. Use the existing expanded grid with local and crystal (including self)
   checks. Control: maximum support as in `probe_arg_coverage.freeze`.
2. Compare the frozen radial potential from the [prior pilot](arg-pilot-2026-12-21.md)
   on the same poses. For the corrected grid, rotate only generated terminal
   N atoms in each proposal with CD offset above 0.4 Å, then repeat both
   filters before ranking. Compare radial and the single combined H-aware
   rule from the parallel pilot; no parameter selection on transfer cases.
3. Keep the masked heavy observations, water, actual site IDs and declared
   masks fixed. No reference coordinates during ranking, no rotamer retries
   after scoring, no change to default preparation. Share identical staged
   inputs within a grid. Recheck case and pose identities before scoring.
4. Report symmetry RMSD on all measurable pairs and mutual passes. Keep
   original shared and legacy results as controls. Primary descriptive
   endpoint: broad pass, target H screen, zero local nuclear Probe severe
   pairs and ≤1 Å, with the original H and the analytical rewrite shown
   separately. Report partial outcomes and refusals. Use exact declared
   variant compatibility for the legacy sidecar. Retain the original
   18-case panel as retrospective only. Do not pool it with transfer.

## Development panel

[Paired results](conjugated-development-2026-12-21.csv) use the first
preparation of each distinct staged input across the four ranking arms
(36 inputs for 72 rows). Shared and legacy used their original saved
outputs. The broad test includes fixed observations, composition, target
state and bonds, ownership, chirality, force-field assembly, local geometry,
coarse H checks and heavy crystal contacts. Combined quality adds the
[site H screen and local nuclear Probe](arg-pilot-2026-12-21.md).
The last two columns show this quality before and after the analytical
ARG H rewrite. Medians use all 18 symmetry-aware errors in Å, including
broad failures.

| Method | Median | Broad | ≤1 Å | Severe local pairs before → after | Quality before | Quality after |
|---|---:|---:|---:|---:|---:|---:|
| Legacy | 3.576 | 4 | 0 | 93 → 103 | 3 | 3 |
| Shared heavy | 3.462 | 11 | 0 | 68 → 87 | 2 | 2 |
| Radial (`contacts`) | 2.412 | 18 | 3 | 8 → 22 | 4 | 7 |
| Combined | 2.491 | 18 | 3 | 12 → 24 | 4 | 5 |
| Corrected radial (`planar`) | 2.412 | 18 | 3 | 13 → 30 | 6 | 9 |
| Corrected combined (`fixed-combined`) | 2.491 | 18 | 3 | 18 → 28 | 4 | 7 |

**Zero hits passed combined quality** in every arm. `trial_plane_grid`
corrected 3,645 proposals across five sites, then reapplied local and
crystal checks to all 13,122 proposals. Admissible indices rose from
2,104 to 2,137; sites with a ≤1 Å candidate rose from 12 to 13. Corrected
radial selected 1LPE and 1B8E at 1.00115 and 1.00250 Å, both misses.
The separate fresh preparation of every corrected radial choice yielded
5 before-rewrite quality passes versus 6 with shared H runs. Do not
attribute stochastic H differences on unchanged proposals to ranking.

`trial_arg_combined` averages within-mask ranks of the frozen radial
enrichment and a soft physical score including directional donors and
repulsion between analytical H and other residues' heavy atoms. Its
original-grid comparison with radial gave 6 wins, 8 ties, 4 losses
(unadjusted exact sign p=0.754). Against shared it won 7/11 mutual broad
passes (mean gain 0.308 Å), against legacy 4/4 (2.326 Å). Across all
18 it regressed against shared by 3.395 Å at 1BVL and 2.349 Å at 1GBS.
Corrected radial won 5/11 against shared and 3/4 against legacy. The
small intersection, related structures and repeated comparisons limit
inference. Controls face the same image veto after preparation; the
ranking arms can select among many prefiltered poses.

## Constraint during reconstruction

The independent reviewer reproduced all five defective heavy candidates
byte for byte. CD offsets were ≤0.0011 Å before regularization and
0.468–1.202 Å afterward. Both optimization and validation use the same
CCD-derived planes. Excluding H leaves CZ/NE/NH1/NH2 planar while
permitting rotation around NE–CZ. An additional CD-containing plane
removed the defect in the reviewer's five replays.

The separate [five-atom trial](conjugated-constraint-2026-12-21.csv)
used `trial_arg_constraint tmp/rank-h-01/grid.json NEW` in an isolated
process. It appended CZ/NE/NH1/NH2/CD at the existing 0.05 Å tolerance
for canonical ARG during shared heavy construction, preserving the original
constraint. Saved snapshots matched all 18 masked observations. All 18
builds retained observed coordinates and added only the six named atoms.
12 heavy candidate files matched byte for byte. The largest CD offset
was 0.00165 Å. No grid ranking was applied.

Replaying the resulting poses with `pilot_arg_readback NEW constraint
NEW/picks.csv`, Probe and the analytical rewrite gave 11/18 broad passes
and median 3.462 Å, unchanged in aggregate from shared. No hits. Site
geometry passed 8/18 before and 18/18 after analytical H; local pairs
rose from 69 to 86 and combined quality fell from three to two. These
are fresh H runs (`tmp/trial-constraint-01`); isolate the causal claim
to the heavy geometry. Test partial masks and cases with observed terminal
atoms separately before any public integration.

## Independent contact and naming checks

On the previous 64 unique preparations, [controlled H replacements](conjugated-h-controls-2026-12-21.csv)
and [partner counts](conjugated-h-groups-2026-12-21.csv) localized 33
of the 44 extra severe pairs to the target ARG itself (52 → 85).
Replacing HG2/HG3 alone gave 145 pairs versus 115 initially and 159
with all side-chain H replaced. Removing external H still gave 89 → 131.
All three accurate poses had χ4 near −60° and HG contacts with NH2
and HH21 after rewriting. The combined term omits these internal pairs.
Including CB hydrogens in local attribution gave 117 → 161. Probe omits
water and lattice mates. The CCD ideal and Reduce 4.15 disagree on
some sibling labels; spatial matching still found 49 new and five lost
pairs. No observed atoms were relabeled.

The [corrected grid](conjugated-grid-2026-12-21.csv) contains 27 hits
on 13 parents. A [retrospective distance check](conjugated-hg-2026-12-21.csv)
placed the same analytical H on every proposal and on intact parent
heavy atoms for comparison. Maximum overlap of HG2/HG3 with either terminal
N or its H used radii 1.20 Å (H) and 1.55 Å (N). Requiring <0.40 Å
would retain 18 hits on nine parents; <0.90 Å retains 26 on 13. Even the
intact 1TIG frame gave 0.458 Å. This distance test differs from Probe
surface contacts. A hard veto at 0.40 Å would discard every accurate
choice available for 1ALB and 1A8Q. Test continuous local torsion
adjustments with internal H contacts before introducing such a veto.

The [amide trial](conjugated-amides-2026-12-21.csv) replaced only two
sidecar-owned NH2 hydrogens per internal site on saved GLN preparations
and observed ASN controls. 1LPE lacked ASN. All 34 placements repeated
identically and preserved heavy atoms. Geometry passes rose from 11 to
17 for GLN and 14 to 17 for ASN; ideal-graph name agreement rose from
7 to 17 and 10 to 17. The names cis to oxygen are HE21 and HD22 under
this convention. Distance clashes rose from 0 to 4 and 1 to 2 respectively;
Probe totals stayed at 7 and 2. All trial checks passed at 14/17 GLN
and 13/17 ASN. These checks cover the terminal amide group only.

## New deposits

[Admission ledger](conjugated-parents-2026-12-21.csv): two of 12
preselected parents qualified; no replacements. Five required explicit
altloc selection. Other refusals involved identity, occupancy, geometry
or terminal anchors. Neither accepted chain matched the 28 training
deposits under the earlier sequence heuristic. Extending the screen to
development structures flagged 2RHE against 1LVE, 1VFA, 1BVL and 1IGM.
Only 1A1X was unflagged. Replaying selection reproduced both grids and
the choice table byte for byte.

[Transfer results](conjugated-transfer-2026-12-21.csv), RMSD in Å.
Here `combined` uses the corrected grid (`p` prefixes mark changed poses).

| ARG | Legacy | Shared | Support | Radial | Corrected radial | Corrected combined |
|---|---:|---:|---:|---:|---:|---:|
| 1A1X A23 | 3.699 | 2.728 | 2.150 | 3.353 | 3.353 | 1.138 |
| 2RHE A17 | 3.161 | 3.639 | 2.021 | 3.115 | 3.079 | 3.019 |

All preparations published. Legacy failed broad geometry twice, shared
failed on 1A1X. All four selectors passed both broad checks before H
rewriting. There are zero mutual broad passes against legacy. Only the
radial 1A1X choice (same pose in both grids) passed combined quality.
[Availability](conjugated-coverage-2026-12-21.csv) separates two failures:
1A1X had one clear hit at 0.919 Å that ranking missed; 2RHE had no hit
even among the original 729 proposals (best 1.075 Å).

All 40 controls returned zero. [Sidecar checks](conjugated-ownership-2026-12-21.csv)
show literal names and exact declared variant compatibility separately.
16 development legacy files needed 656 parent-name interpretations;
the two transfer legacy files needed 36 and 8. Shared required none.
The original `.dat` bytes were retained.

## Reproduction notes

These are private replays requiring saved runs. The retained development
roots under `tmp/` are `rank-h-01`, `trial-control-01`, `trial-plane-grid-01`,
`trial-arg-combined-01`, `trial-combined-replay-01` and `trial-fixed-replay-01`.
`trial_summary development OUTPUT.csv` joins the controls and four
ranking arms in that order of preference for shared staged PDB digests.
`trial_hg_contacts tmp/trial-plane-grid-01/grid.json OUTPUT.csv`
computes the retrospective overlap check. Amide and reviewer artifacts
are in `trial-amide-h-final`, `critic-conjugated-dec21`, `critic-arg-h3`
and `critic-transfer3-review` under `tmp/`.

For the transfer comparison, run modules via `python -m scripts.NAME`:
`trial_transfer choose tmp/trial-new-01/panel tmp/trial-new-01/grid NEW`,
then `trial_transfer NEW PROBE` using Probe 2.18.211005, then
`trial_summary NEW OUTPUT.csv`. `NEW` must be a fresh directory. It holds
the blind choices, grids, preparations, failures and analytical replays.
Use one CPU thread and the checkout on `PYTHONPATH`. The preparation
platform remains automatic. Repeating H generation can change outcomes.
