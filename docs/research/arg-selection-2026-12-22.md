# ARG selection and hydrogen regressions

These are retrospective follow-ups to the [local refinement study](arg-local-2026-12-22.md).
The same 18 development and ten transfer masks were reused. Five transfer
cases had no detected sequence overlap under the earlier screen. No new
independent proteins were tested. All methods here remain private.

## Five starts

On the corrected grid take the first five poses by decreasing frozen
radial score, preserving grid order on ties. Use the original local χ
refinement independently, reject failed full steps and maximize original
radial score minus four times the final objective. Keep the earlier rank
on ties and refuse if all fail. This differs from `guarded`, which can
shorten an image-rejected step from a single start. Of [140 attempts](arg-attempts-2026-12-22.csv),
10/90 development and 9/50 transfer steps failed crystal checks.

Quality requires broad readback, site H geometry and zero expanded local
Probe pairs including HB2/HB3. Hits additionally require six-atom RMSD
≤1 Å, allowing NH1/NH2 exchange without superposition. All rows below
use analytical H. Medians include every published pose.

| Panel | Method | Median Å | Broad | Quality | Hits |
|---|---|---:|---:|---:|---:|
| Development | Guarded | 2.325 | 18/18 | 16/18 | 5/18 |
| Development | [Five starts](arg-five-2026-12-22.csv) | 2.326 | 18/18 | 17/18 | 5/18 |
| Transfer | Guarded | 1.778 | 9/10 | 7/10 | 3/10 |
| Transfer | [Five starts](arg-five-transfer-2026-12-22.csv) | 1.214 | 10/10 | 9/10 | 4/10 |

With the initial H, five starts gave 7/18 and 6/10 quality passes,
including 1/18 and 3/10 hits. Exact-name heavy RMSD yielded zero hits
on either panel. All 28 outputs retained observations and heavy edges.
The extra transfer hit is 1REX A5 (2.225 → 0.745 Å), related to training
and other transfer cases. Among the five unflagged cases hits remained
1/5 and median error increased 1.332 → 1.457 Å.

Across all ten mutual initial broad passes vs guarded, two improved,
five were unchanged and three worsened (1A19 +1.205, 1BM8 +0.126,
1RHB +0.317 Å). Mean error increased 0.010 Å despite the median gain.
Against shared-heavy, four of six mutual passes improved, mean gain
0.710 Å. No legacy output passed broad admission. On development,
five starts recovered both prior full-step refusals but also worsened
1A32 by 1.531 Å. These data do not establish non-inferiority.

## Why 1WBA was missed

The [independent ranking audit](arg-rank-review-2026-12-22.csv)
reproduced all 20 original and corrected radial winners. On 1WBA the
only corrected hit, pose 319, ranked 169/229. Its CG lies 3.020 and
3.008 Å from ASN15 C and O. These terms account for 66% of its score
deficit vs pose 488. The corresponding deposited distances are 3.665
and 3.761 Å. Nine of ten pools show negative correlation between score
and contact count within 5 Å; the median Spearman coefficient is −0.591.
This association warrants an exposure control before changing weights.

In a [separate scoring check](arg-images-2026-12-22.csv) we added radial
counts for nonidentity images of typed fixed atoms including waters.
The original crystal veto already covers generated self images. This
changed six development and five transfer winners, changed mean error
by +0.223 and −0.112 Å respectively, and gained no hits. No 1WBA score
changed. This arm only measures proposal selection.

**Reference-selected diagnostic, excluded from predictive results.**
After the review, `next_arg_oracle` deliberately opened the parents
to select the closest corrected candidate for each transfer case.
This [diagnostic table](arg-oracle-2026-12-22.csv) has seven starts
within 1 Å, three passing quality with original H and two with analytical
H. After full refinement six remained within 1 Å and five passed with
analytical H. 1RFB failed the image test. For 1WBA, pose 319 passed
quality with both H placements. Refinement moved it from 0.972 to
1.119 Å. Even an ideal starting choice can lose accuracy. The first
diagnostic replay repeated H preparation for two previously staged
steps; the table uses the reconciled run with all matching earlier
stages reused by digest.

## Hydrogen controls

The [contact review](arg-h-pairs-2026-12-22.csv) covered 88 published
rows (61 distinct PDBs). Five new broad geometry failures arose in
four distinct structures from same-residue contacts. In guarded 1RHB,
analytical H gave CG–HH21 1.845 Å and NH2–HG3 1.716 Å. HG3–HH21
reached 0.822 Å. Five starts resolved broad geometry but left one
Probe pair at RMSD 0.972 Å. On the earlier support choice for 1REX,
HH21–TYR124 C crossed the Probe threshold (gap −0.389 → −0.451 Å)
without a broad failure.

The [conservative replacement trial](arg-gate-2026-12-22.csv) kept
initial broad and site passes. Otherwise it accepted analytical H
only after broad and site passes with zero severe distance pairs
touching rewritten H. Unresolved rows retain their original outcome.
It used archived broad flags and recomputed ownership, topology, site
and contact checks. Probe and RMSD entered only after selection.
Guarded kept five, replaced three and left 1RHB and 1REX unresolved:
10/10 broad, 7/10 quality, three hits. No initial quality pass was
lost across the 88 rows, but the rule missed an analytical quality
gain on the support choice for 2I1B. Repeated methods are correlated.

[Bounded H fitting](arg-hfit-2026-12-22.csv) started from analytical
H on the ten guarded poses. Rigid CH2 rotations were limited to ±3°
per component, planar NH rotations to ±6°. A soft overlap penalty and
rotation restraint selected the result without Probe. Nine successful
fits repeated byte-for-byte; 1WBA failed optimization twice. Quality
fell from 7/10 to 6/10, with the original 1RHB conflicts unresolved.

## Reproduction

From the checkout use `python -m scripts.NAME` with the previous study's
local artifacts and Probe 2.18. Run `next_arg_rank` then
`next_arg_rank_transfer` in fresh output locations. The archived
development script predates comparison reporting; the transfer check
compares the syntax trees of `shortlist` and `select` with that snapshot.
`next_arg_images` and `next_arg_gate` take `freeze DIR` then `score DIR CSV`.
`next_arg_oracle DIR PROBE CSV` is explicitly reference-dependent.
`next_arg_hfit DIR PROBE` runs the H-only comparison. Local evidence:
`tmp/next-arg-rank-01`, `tmp/next-arg-rank-transfer-01`,
`tmp/next-critic-rank01`, `tmp/next-critic-h01`, `tmp/next-gate-01`,
`tmp/next-images-01`, `tmp/next-arg-hfit-01` and
`tmp/next-arg-oracle-{01,02}`.
