# Where CCD81 loses accurate ARG poses

The [previous local trial](arg-light-2026-12-22.md) is the comparator.
All 34 X-ray masks are retrospective: 18 development, ten transfer and
six later masks. The 24 reserved deposits remain sealed. All interventions
are private, one internal ARG per mask, six missing heavy atoms after CB.
Keep observed coordinates, waters, graph, identifiers and original cutoffs.

## What all 81 refinements can reach

[Per-mask diagnostic](ccd-masks-2026-12-22.csv) ·
[Gate counts](ccd-coverage-2026-12-22.csv) ·
[Rank cutoffs](ccd-ranks-2026-12-22.csv)

Freeze every proposal and refinement before comparison with the parent.
Measure direct six-atom RMSD ≤1 Å, allowing NH1/NH2 exchange. Of 34 masks,
12 had a close initial pose and ten retained one after heavy geometry and
crystal checks. After refinement, 25 had a close pose, including 23 with
an admissible one. All 36 close refined poses passed heavy geometry; 33
passed all step checks. Crystal contacts excluded the last close pose for
1LPE and 1RFB. Nine masks never reached 1 Å after refinement.

Of the 23 reachable masks the original shortlist kept 12, and the final
score selected seven. Keeping 40 would cover all 23, yet the same final
score selects only eight even with all 81. These are heavy-coordinate
diagnostics. They have no downstream H or Probe qualification.

## Six frozen selection rules

Use the [same CCD grid and solver](../../scripts/ccd_rank.py) with
χ1–4 at −60°, 60°, 180°, then ±25° refinement and local H rotations.
Initial steric energy uses unrounded points. Radial contact enrichment
uses the initial rounded pose, the masked asymmetric unit and the
[fixed weights](arg-pilot-training-2026-12-21.json). Maximize radial
minus four times the steric objective; use zero for an absent radial
term. Keep up to five starts, ties by grid index. The final objective
includes angle penalties and fitted H, with ties by shortlist order.
The optional screen excludes initial crystal overlaps including self.
All methods still require final crystal clearance. No replacement starts.

The primary comparison was `both` vs `steric`. Freeze before full preparation
and parent readback. The 204 decisions share 247 distinct refinements and
58 distinct staged winners, including 32 SHA-checked prior preparations.
Identical stages share a preparation. Rebuild the 11 analytical H on the
selected heavy frame for the primary endpoint. Broad checks include readback,
topology, geometry and images. Quality adds target H geometry and zero
expanded severe nuclear Probe pairs, including HB2/HB3. A full hit also
requires symmetric RMSD ≤1 Å. Use the same Probe 2.18 exclusions as before.

| Rule | Initial screen | Radial term | Close in five | Published / broad | Quality | Full hits |
|---|---|---|---:|---:|---:|---:|
| steric | no | none | 12 | 32 / 32 | 28 | 6 |
| screen | yes | none | 15 | 34 / 34 | 29 | 6 |
| radial | no | both stages | 12 | 31 / 31 | 28 | 5 |
| both | yes | both stages | 13 | 34 / 34 | 31 | 7 |
| shortlist | yes | initial only | 13 | 34 / 34 | 29 | 6 |
| final | yes | final only | 15 | 34 / 34 | 31 | 7 |

[All choices, failures and hashes](ccd-rank-2026-12-22.csv) ·
[Paired comparisons](ccd-pairs-2026-12-22.csv)

The original two refusals (1LVE, 1RFB) were resolved by screening; radial
alone also refused 1BM8. Of 2,754 poses, 2,266 passed the initial screen.
The full independent raw image decisions agreed on every pose. Screening
would discard 32 starts that later pass refinement, none within 1 Å here.
All 247 selected attempts matched the exhaustive sweep on both digests,
heavy and H coordinates, issues and final energy.

`both` and `final` gained 1BM8 and 2CKX and lost 1LKI. They chose different
winners on 1A32, 1IHB and 1VFA. `both` left expanded Probe contacts on
1BFG, 1BVL and 1BGF. The last was close (0.744 Å). No rule had an exact-name
full hit. On 32 mutual broad passes `both` improved seven, worsened ten
and tied 15; median symmetric error changed 1.776 → 1.689 Å.
Large regressions include 1VFA (1.921 → 4.462 Å) and 1WBA
(1.799 → 3.868 Å). Both recovered refusals passed quality but missed
1 Å (1LVE 1.314 Å; 1RFB 3.655 Å).

The independent results audit repeated selection over all 2,754 poses,
checked graph, `.dat` ownership and observations and reproduced analytical
H digests for all 58 distinct winners. Probe 2.18 was repeated on 16
outputs including changed hits. `shortlist` and `screen` chose identical
winners throughout. Use `final` as a research control for testing new
selection rules: it retained 15 close starts across distinct masks and
matched the primary hit count. Keep the public backend unchanged.

| Panel | Steric → both hits | Median Å on mutual broad passes | Pairs |
|---|---:|---:|---:|
| Development | 1 → 0 | 2.157 → 2.527 | 17 |
| Transfer | 2 → 3 | 1.223 → 1.112 | 9 |
| Later six | 3 → 4 | 0.903 → 0.547 | 6 |

Including the two earlier pre-grid exclusions gives 4/8 for `both` on
the later panel. Only four of 34 historical legacy preparations passed
broad checks after analytical H. `both` was closer on those four (median
3.735 vs 5.636 Å). This small, selected intersection cannot establish
non-inferiority. The earlier radial-five control with inherited starts
still had ten full hits.

An independent critic reproduced 34,667 training contacts from 161 ARG
in 28 structures and all 147 weights exactly. The critic also checked all
162 image decisions on 1LVE and 1RFB. Excluding five transfer flags
(1A19, 1REX, 1HHL, 1HEL, 1OPA) leaves 4 → 5 full hits on 29; also omitting
the related development group 1LVE/1VFA/1BVL/1IGM leaves 4 → 5 on 25.
This second sensitivity analysis was added after design review. Remaining
observations may still be correlated; retained water can inform placement.

## Why exact names and symmetric errors disagree

The [independent naming diagnostic](ccd-naming-2026-12-22.csv) compared
CD–NE–CZ–NH1 torsions. All 34 ideal CCD seeds placed NH2 cis to CD,
all 34 parents placed NH1 cis, and all 32 original steric winners preserved
the seed convention. The [ARG component](https://files.rcsb.org/ligands/download/ARG.cif)
has different model and ideal orientations. `scripts.ccd_naming` applies
a retrospective NH1-cis scoring convention before reading parents.
This changes exact errors on 32 winners (17 improved, 15 worsened;
median 1.914 → 1.807 Å; 0 → 7 within 1 Å). Each symmetric error stays
identical. No structure changed and no new full hit was earned.

Do not swap observed atoms or silently exchange chemical graph labels:
CCD distinguishes charge and bond order. Any future normalization needs
unambiguous generated ownership, matching HH11/HH12 and HH21/HH22,
`.dat`, atom identities, external links and restraints checked together.

## Native nonwater context

The [native control](ccd-native-2026-12-22.csv) used archived heavy parents
with successful whole-parent chemical qualification, strict cell/frame,
unit occupancy and complete observed target in the original deposit.
Select the first internal ARG in file order within 8 Å from CB to a
nonwater heavy HETATM. 1CTF, 1CA2 and 1STP had no eligible site. The
original steric search on 2GBP A158 passed all five steps with
`ForceField.createSystem` blocked. It preserved the observation graph,
21 CONECT records, 214 waters and 13 nonwater HETATM records. CB was
7.945 Å from BGC O2. Minimum side-chain distance to nonwater heterogens
was 2.788 Å native and 2.843 Å reconstructed; symmetric / exact error
0.445 / 1.414 Å. Legacy parent qualification failed for 2GBP. No subsequent
prepare, H audit or general mixed-complex accuracy claim.
Independent replay matched all five attempts and the winner. The parent
included added OXT A309; `internal` counts eligible internal residues
examined before stopping (five of six for 2GBP). The nearest pair changed
from NH1–O2 to NH2–O2. Similar distance alone establishes neither hydrogen
bonding nor the causal effect of retaining glucose. The native freeze
manifest covers data files only; code is tracked in this commit.

## Cost of the original steric search

The [in-memory variant](../../scripts/ccd_fast.py) reuses the parsed fixed
environment and one topology per mask. Only six generated positions vary.
It binds private Python functions to their local dependencies and relies
on the current ARG-specific audit implementation. All 170 attempts matched
the original traces including H, all 32 winners matched byte-for-byte, and
both original refusals remained. Shared solver code limits independence.

* [Same-process paired timing](ccd-fast-2026-12-22.csv): one warmup each,
  six masks twice in alternating order, cache clearing outside timers.
  Original and fast medians 805 and 427 ms, median paired speedup 1.99×,
  faster on 12/12. Shared peak 185.5 MiB.
* [Separate warm processes](ccd-cost-2026-12-22.csv): one thread, one
  warmup per method, two rounds on six masks. Fast vs seeded PDBFixer
  medians 261 vs 245 ms; peaks 170.8 vs 109.9 MiB. All 26 outputs and
  statuses including warmups matched their archives. PDBFixer returned
  coordinates after exhausting retries on 1KEX twice (51.54 and 39.80 s).
  Median paired fast/PDBFixer ratio 0.869 overall and 1.061 excluding
  1KEX. System load was uncontrolled; previous retries took much less time.

These are warm search costs, excluding downstream preparation. PDBFixer
uses seeded rebuild and serialization with a preservation check. CCD adds
grid generation, refinement and heavy/image gates. The six-rule ranking
experiment did not use this fast path. No general speed advantage follows.

## Replay

Use the local archives described in the previous trial, `PYTHONPATH=src:.`,
the scientific environment, pinned Probe and one thread per numerical
library. Retain all original output directories; fixed-path drivers require
a fresh workspace with the input archives. Imported helpers are from
`e9480fe`; the run manifests hash selected drivers, not every dependency.
The previous report records the panel import-order hash change.

* `scripts.ccd_availability freeze`, then `report FREEZE_SHA256`.
* `scripts.ccd_rank freeze ROOT`, `replay ROOT`, `report ROOT CSV`,
  then `scripts.ccd_pairs CSV SUMMARY`. The ranking driver uses the
  historical light-seed archives and copies verified control preparations.
* `scripts.ccd_native freeze` then `readback` with an empty output
  directory `tmp/ccd-native-01` and the archived parent inputs.
* `scripts.ccd_fast_bench NEW_DIRECTORY` on macOS with VECLIB also limited
  to one thread; `scripts.ccd_cost` uses the previous warm plan.

Archived `freeze.json` SHA-256 values:

```
ccd-rank-01          c7dadbcf0146145d4e2e08d14a1a01cfd08a73949a5651e7d22981f596d00d9d
ccd-availability-01  4dd5e861b950baf782be31ec876515c38afb02846f9a012dfcda15730744f988
ccd-native-01        d686f42f767f1fac33643238889e56aa04fdd5b79a82cfca17974d9572b25033
```
