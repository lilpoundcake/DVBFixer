# Final selection on the screened CCD81 shortlists

Retrospective follow-up to the [CCD81 trial](ccd-ranking-2026-12-22.md).
The 24 reserved structures remain sealed. No public backend changes.

## Frozen design

Use the original `final` shortlists from masked inputs, one internal ARG
after CB per structure. Each has five starts chosen by steric score after
the initial heavy crystal screen. The 25 step refusals remain refusals.
Of 34 masks, 17 have five admissible alternatives, 12 have four, three
have three, one has two and one has only one. Neither the candidate set
nor the optimization depends on the new score.

The [factorial experiment](../../scripts/contact_rank.py) maximizes
`radial − 4 × after + bonus` with ties in original shortlist order.
`after` is the frozen local objective including angular penalties and
fitted side-chain H. The radial function uses the original 147 weights
and either the initial rounded pose or the refined rounded heavy atoms.
The primary comparison uses refined radial plus the bonus against the
old initial radial without it. Both individual changes are controls.

For the bonus, construct analytical H on the final heavy frame and
score only the five guanidinium N–H groups. Award two points per pair
in a maximum matching of H to protein O, each used at most once.
Require N–O 2.6–3.5 Å, H–O 1.6–2.5 Å and N–H–O ≥135° inclusive.
Candidates are other canonical residues' backbone O, ASP/GLU side-chain
O assuming standard carboxylates, and ASN/GLN side-chain carbonyl O.
Only unit occupancy and blank altloc. Exclude OXT, water, heterogens
and crystal mates from the bonus. No explicit acceptor orientation or
environment protonation inference. These are geometric opportunities;
the radial term can already reward the same polar neighbors.

The [145 score records](contact-scores-2026-12-22.csv) contain 128
zeroes, 11 singles and six doubles across 12 masks with any match. The
bonus changed two choices with initial radial and one with refined
radial. No score ties for first place. Selection was independent of
reference coordinates, prepared artifacts and downstream scores. The
new downstream jobs could run concurrently with scoring because they
cover every admissible pose regardless of its rank.

`tmp/contact-rank-01` SHA-256:

```
freeze.json         9ceac48b9d99d95189cd07f7564c5da867bdf245841c05a5b361ba18e2af6741
sealed-winners.csv  b6b9d693f859461590b9a348b4a1bfac46ff13858971d494360526c86f558566
```

Quality requires broad readback, site H geometry and zero expanded
severe nuclear Probe pairs, including HB2/HB3. A full hit also needs
direct symmetric RMSD ≤1 Å, allowing NH1/NH2 exchange. Report exact-name
hits separately. The five transfer flags and related development cluster
are unchanged. Reused masks, shared structures and retained water limit
generalization.

## What changed before preparation

The critic independently reproduced all 145 match counts and final
energies, the radial terms within 1.42 × 10⁻¹⁴ and all [136 selections](contact-winners-2026-12-22.csv).
The independent exhaustive sweep agreed within 5 × 10⁻⁸ Å RMSD.

| Radial evaluated at | Bonus | Changes vs initial | Heavy ≤1 Å | Median symmetric Å |
|---|---|---:|---:|---:|
| Initial | no | 0 | 8 | 1.689 |
| Initial | yes | 2 | 10 | 1.557 |
| Refined | no | 8 | 10 | 1.560 |
| Refined | yes | 9 | 11 | 1.405 |

Across 34 masks the primary comparison improves eight errors, increases
one (1BGF 0.744 → 0.748 Å) and leaves 25 unchanged. Mean change −0.227 Å.
Recomputing radial recovers 1B8E and 1LKI. With refined radial the bonus
changes only 1HEL (1.754 → 0.334 Å), a relative of training structure
1LZ1. With initial radial it also changes 1RHB (1.223 → 0.681 Å).
The interaction in heavy hits is −1. No original exact-name heavy hits.

The separate [water ablation](contact-water-2026-12-22.csv) zeroed only
the HOH channel in the final radial term. Waters stayed in the structures,
steric objective and checks. Without the bonus this changed four initial
and five refined choices; each median rose to 1.794 Å. The sets within
1 Å stayed identical. This measures a contribution to ranking only.

## Full preparation of every admissible pose

[All attempts](contact-attempts-2026-12-22.csv) ·
[Readback and digests](contact-all-2026-12-22.csv) ·
[Per-mask attainable hits](contact-ceiling-2026-12-22.csv) ·
[Paired results](contact-summary-2026-12-22.csv)

Of 170 starts, 145 passed step checks. Reuse 52 identical staged
preparations with verified hashes; run 93 fresh automatic-platform
preparations. All 145 published, preserving observations, graph and
`.dat`. After analytical H, 141 passed broad checks, all 145 passed
site H geometry, and 97 passed quality. Of the 48 quality failures,
44 had only expanded Probe findings, three also failed geometry and
one failed only geometry. Two masks had no quality pass.

| Selection | Quality | Full hits | Development | Transfer | Later six |
|---|---:|---:|---:|---:|---:|
| Initial | 31 | 7 | 0 | 3 | 4 |
| Initial + bonus | 30 | 8 | 0 | 4 | 4 |
| Refined | 31 | 9 | 1 | 3 | 5 |
| Refined + bonus | 31 | 10 | 1 | 4 | 5 |
| Any admissible pose in five | 32 | 13 | 3 | 4 | 6 |

All four ranking rules had 34 broad passes. The primary arm kept every
previous hit, gained 1LKI and 1BGF from recomputing radial, and gained
1HEL from the bonus. The full-hit interaction is zero. At 1BGF the
slightly higher RMSD cleared an HH22–GLU39 HG2 conflict. A new quality
failure at 1B8E offsets this gain in the quality count. Omitting the five
transfer flags gives 5 → 7 full hits out of 29; also omitting the related
development group gives 5 → 7 out of 25. Neither sensitivity analysis
shows a benefit from the bonus over refined radial alone. The water
ablation retained seven and nine full hits respectively.

The original eight-mask denominator for the later six gives 5/8 including
two pre-grid exclusions. On just four mutual broad passes against archived
legacy, median error was 3.628 vs 5.636 Å, all four closer. This cannot
establish a population advantage. Ten full hits tie the earlier radial-five
count with inherited starts.

Seventeen admissible poses across 15 masks were within 1 Å. Four failed
Probe: 1B8E (HD3–GLN35 HA), 1RHB (HH22–LEU35 HD23), an alternative
1KEX (CZ and NH1 against ASN28 HA), and the earlier 1BGF pick.
1KEX and 1BGF each had another passing close pose. That leaves 13
attainable hits under this preparation, of which the primary rule missed
1A32, 1IHB and 1GVP. This retrospective upper bound uses the parent
only for evaluation. It cannot be used to select candidates.

An independent audit reproduced all 145 analytical H records and verified
digests, ownership and topology. Fresh Probe 2.18 output matched byte for
byte for 20 distinct winners at changed sites. This verifies saved poses.
On changes of winner, 1,090–1,788 surrounding H positions differed, so
these comparisons alone cannot isolate the effect of target geometry.

## Paired naming experiment

The [paired CPU runs](contact-cis-2026-12-22.csv) used the original
`final` winners before testing the new contact rule. Only for a fully
generated, unambiguously assigned, unlinked pair, exchange the two N
coordinate fields before H placement to make NH1 cis to CD. Keep the
named CCD graph and charge/order representation. Do not edit observed
atoms. Require each prepared terminal N to have its own two H and CZ,
and verify the heavy graph, elements and `.dat` after readback.

| Original selections | Broad | Quality | Symmetric hits | Exact hits |
|---|---:|---:|---:|---:|
| Archived automatic H | 34 | 31 | 7 | 0 |
| Fresh CPU, unchanged | 32 | 28 | 5 | 0 |
| Fresh CPU, NH1 cis | 32 | 28 | 5 | 5 |

All 68 CPU preparations used the same seed and one CPU thread. Paired
analytical H quality and symmetric success stayed identical by mask,
although individual Probe pair counts can change. Median exact error
fell from 1.918 to 1.689 Å (21 improvements, 13 regressions). The CPU
control itself lost 1BM8 and 1REX to geometry and 1RCB to expanded Probe
relative to the archive. Keep automatic and CPU comparisons separate.

The independent critic traced each geometry loss to a generated water H:
1BM8 ARG9–HOH435 H2 (1.791/1.796 Å control/cis) and 1REX ARG5–HOH235 H1
(1.657/1.656 Å), below 1.85 Å. Replacing only the corresponding water H
from the archive in diagnostic copies cleared all four failures. The O
positions were unchanged. Probe excludes water. For 1RCB, ILE32 HD13
clashes with ARG47 HE. The archive had no pinned H seed, so the role of
platform cannot be isolated. No diagnostic substitutions count as repairs.

The [paired CPU comparison of both rankings](contact-cis-cpu-2026-12-22.csv)
reused 25 identical pairs after digest checks and ran 18 new preparations
for nine changed sites. All 68 new-ranking entries underwent readback.
With original names, broad remained 32, quality rose 28 → 29 and full hits
rose 5 → 8, gaining 1LKI, 1HEL and 1BGF without losing a hit. Median error
on the 32 mutual broad passes fell 1.774 → 1.560 Å. Excluding both groups
left 4 → 6 hits on 25 masks. NH1-cis kept every quality and symmetric
outcome and raised exact hits from zero to eight for the new ranking.
Water clashes remained. These are single-seed controls, not evidence of
robustness across H placements.

## Measured search costs

[Warm paired runs](contact-fast-2026-12-22.csv) and
[independent repeat](contact-fast-repeat-2026-12-22.csv): macOS, one
thread, six masks twice in alternating order after one warmup per arm.
The first attempt `tmp/contact-fast-01` stopped during warmup on a nested
function binding error. `-02` is the complete corrected run. The private
driver reuses the in-memory solver, stops initial self-image tests once
five clear starts are found and evaluates initial radial only on them.
It relies on private Python function bindings, macOS RSS units and psutil.
The critic reproduced all 170 starts, including H, coordinates, issues,
scores and hashes, and all 34 original `final` decisions.

Steric vs `final` warm medians were 165.0 vs 186.5 ms, and 176.1 vs
198.5 ms on repeat. Both median paired ratios were 1.090. First-run
paired difference +13.6 ms; six pairs with unchanged starts +9.8 ms,
six with changed starts +22.4 ms. Median screen and radial portions
were 4.39 and 2.45 ms. Peak 181.39 MiB is shared by the process.
These timings exclude downstream preparation and cannot be compared
directly with previous PDBFixer measurements on different system loads.

The [complete fast rescoring experiment](contact-rescore-2026-12-22.csv)
ran `contact_fast.search` once per mask, then reused its attempts without
refitting. All 145 component scores and all 34 decisions including margins
and output digests matched the frozen primary arm. A fresh warm process
measured 188.00 ms for `final`, 4.00 ms for rescoring and 191.80 ms total
(medians of 12 calls, two with a changed winner). Median relative addition
2.29%. This research wrapper requires exactly five distinct starts.

## Reproduction

Use the retained `tmp/ccd-rank-01` and masked input archives described in
the CCD81 report, with the same environment, `PYTHONPATH=src:.`, pinned
Probe and thread limits. Keep fresh output paths separate from retained
evidence. The fixed-path experiments need a workspace with the original
inputs and no previous outputs at their destinations.

* `python -m scripts.contact_rank freeze ROOT` writes scores before
  readback. `winners` sorts each group stably. The archived winner file
  lists `arm,source_sha,index,staged_sha,margin` in arm then mask order.
  `python -m scripts.contact_rank report ROOT PIN TABLE` checks the frozen
  digests and baseline before emitting the four-arm comparisons.
* `scripts.contact_water freeze` seals the water ablation; `scripts.contact_ceiling`
  takes the full audit CSV, output path and the two published winner CSVs.
* `scripts.contact_all freeze prepare audit report` produces `TABLE`
  (`tmp/contact-all-01/report.csv`); the driver's freeze hash assumes
  the original archive paths. `contact-all-01` includes the 25 refusals.
* `scripts.cis_trial` uses `freeze`, `replay`, `report` with a run directory.
  `scripts.cis_contact` uses the same three commands with fixed directories
  and the verified original CPU artifacts.
* `scripts.contact_fast NEW_DIRECTORY` and `scripts.contact_rescore` (create
  `tmp/contact-rescore-01` first) use one thread including VECLIB. The
  latter reads the sealed decisions under `tmp/contact-rank-01`.
