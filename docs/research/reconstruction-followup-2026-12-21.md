# Side-chain selection: transfer, joint masks and independent review

Private research on `feature/chemical-reconstruction`, following the
[original grid study](grid-ranking-2026-12-21.md). No change to public preparation.

## Transfer

[Parent manifest](followup-parents-2026-12-21.csv) and
[mask-level observations](followup-panels-2026-12-21.csv). Source: RCSB PDB
downloads by ID. The two convenience samples were screened separately.
These are additional deposits; independence from prior research by fold or
sequence has not been demonstrated. Admission was conditional on the intact
parent workflow. Retain the listed background completions (including several
side chains in 1QAU). All grid targets were observed in the original deposits.
No gaps were targeted. Waters and partner chains stayed in the input.

Use `scripts.probe_long_rotamer_transfer --prepare-only` with the first
eligible internal site per long residue type in file order, deleting only
atoms beyond CB. For antibody fragments `--target-chains` takes a JSON map
from PDB ID to a list of allowed chain IDs (manifest `targets`, case sensitive).
Run `scripts.probe_crystal_colony` on cases with a start, followed by
`scripts.probe_grid_fallback` and `scripts.probe_grid_strict` with the same
panel and grid. The first two use the original study protocol. SCALE matrices
agreed with the Gemmi frame to 1e-6 and had zero offsets on these grid inputs.

| Panel | Parents | Masks | Guarded passes | Pass and ≤1 Å | Median Å, guarded / legacy on paired outputs | Closer vs legacy |
|---|---:|---:|---:|---:|---:|---:|
| Expanded | 7/25 | 34 | 32 | 6 | 2.173 / 3.069 | 24/32 |
| Antibody | 3/8 | 15 | 13 | 3 | 1.692 / 2.674 | 9/13 |

Expanded: 1IHB A20 lacked a start (severe clash); 1QAU A54 failed all
three choices. The two admitted multichain structures were 1IHB and 1CHO.
Legacy passed 4/34; guarded was closer on two of those four. Shared passed
30/34; guarded was closer on 10/30 mutual passes. On 32 paired outputs
against shared, guarded won 12, tied six and lost 14. Seventeen guarded
errors exceeded 2 Å. No ARG hit. The legacy median on the 33 masks with
starts was 3.038 Å; this differs from the paired median above.

Antibodies: 1VFA, 1BVL and 1IGM qualified. 1VFA A6 failed geometry and
1BVL A6 produced GLH. The original scorer marks several GLH rows as
passing using GLU chemistry; exclude them from canonical admission. The
guard rejected this site. Legacy passed 0/15; no mutual-pass comparison
is possible. Against shared, guarded won five, tied three and lost five
on paired outputs, with five wins on 12 mutual passes. The limited sample
does not establish performance on antibody–antigen interfaces.

## Independent review of the earlier 40 masks

An independent reviewer reproduced the original totals. Resampling eight
parents with replacement (all 6,435 multinomial count vectors, retaining
five masks per parent) gave mean paired RMSD changes of −0.622 Å vs legacy
(95% percentile interval −1.141 to −0.156) and −0.627 vs shared (−1.041 to
−0.163). A parent-level Student interval vs legacy reached +0.019 Å;
the two-sided sign-flip p-value was 0.0781. Inference is sensitive to
the method. Only six guarded cases passed within 1 Å without a severe
local nuclear Probe pair. The difference in the proportion with any such
contact vs legacy was −5 percentage points (interval −25 to +15).
No new Probe runs are claimed for the transfer panels.

The [reverse-order control](followup-support-first-2026-12-21.csv) used
the same saved preparations, preferring support before crystal then shared.
It selected 37 support and three shared, passed 40/40, had eight hits and
median 1.733 Å. Crystal-first improved mean RMSD by only 0.095 Å. This is
a retrospective comparison. Reusing the geometry test for selection and
evaluation favors guarded methods.

## Reproducibility and chemistry

[Strict replay](followup-strict-2026-12-21.csv) regenerates indices, checks
the stripped start, recreates the entire staged input in its historical
generated-atom order, checks output coordinates and unique ownership metadata,
and records digests. These are replay digests, not contemporaneous signatures.
The extra global H screen requires one heavy parent, 0.7–1.5 Å bonds,
sibling separation ≥0.8 Å and H–X–H angles 60–160°. These broad bounds
screen gross defects. Each fallback also checks generated heavy atoms against
crystal images of the retained environment and its own generated atoms
(reject overlap ≥0.9 Å); NMR has no image check. `inf` denotes no nearby
image inside the search sphere. Hydrogen images are outside this check.

On transfer, strict replay retained 31/34 expanded (median 2.089 Å) and
13/15 antibody choices. 1QAU A34 failed geometry for crystal and image
checks for both alternatives. Pooling the 44 retained outputs only:
9 hits, median 1.922 Å vs legacy 2.800 and shared 2.289. Errors above
2 Å: 21 vs 33 and 24. Strict won 32/44 vs legacy (2/4 on mutual local
passes) and 16/44 vs shared (nine ties; 14/41 on mutual local passes).
These comparators use original local admission; the added vetoes were
applied to the experimental selection. The five missing cases remain
failures in the declared denominator of 49.

The earlier 40 choices survived. On the older 36 masks, 29 survived vs
34 under the earlier rule. Four 2LYZ cases switched to shared. Seven
refusals: 1PHT A7/A18 and 2LYZ A12/A14/A35/A68/A114. Some rejected H
distortions affected background residues. The reviewer found a 0.425 Å
contact to the generated ARG18 symmetry mate and 0.847/0.670 Å contacts
in the old ARG68/114 fallback choices.

[Three targeted retries](followup-retries-2026-12-21.csv) recomputed
support after the complete image veto and prepared up to three candidates
per site. The initial exploratory run scored before writing final decisions;
the recorded repeat froze decisions before scoring. Rank one passed in all
three: 1PHT ARG18 changed from index 225 to 187 (1.817 → 4.140 Å);
2LYZ ARG68 and ARG114 reused the original crystal indices 61 and 403
(0.565 and 2.060 Å). New H runs passed on unchanged heavy poses. These
repeats do not erase the earlier failures or demonstrate deterministic H.

[2LYZ GLH35](followup-glh-2026-12-21.json): the explicit acid graph requires
HE2 on OE2. Extending only the generated OE2 along CD–OE2 from 1.219 to
1.342 Å and regenerating H passed the acid-specific audit. Exact-name RMSD
remained 3.007 Å. The first trial compared floating-point OpenMM conversions
directly and was refused; the recorded repeat compares all staged coordinates
at serialized PDB precision. No oxygen exchange or generic GLH admission.

## Other experiments

* [ARG](followup-arg-2026-12-21.csv): on the eight earlier ARG masks, a
  local research-only PyRosetta Dunbrack χ1–4 mixture with 15° smoothing
  times crystal support passed 8/8, one hit (1RCB ARG47, 0.994 Å).
  Median 3.257 Å vs unguarded crystal 2.711 Å, four wins against each
  of crystal and legacy. No tables shipped; production permission remains open.
* [Double masks](followup-double-2026-12-21.csv): nearest observed CB pair
  among each parent's five targets, both hidden together. Independent
  proposals on the common damaged input passed heavy compatibility. After H,
  shared passed 8/8 (median 2.499 Å), legacy 0/8 (2.443), crystal 5/8
  (1.989), support 6/8 (2.177). Each grid method improved seven RMSDs vs
  shared, with one passing hit. Four identical selections shared H runs.
  These use the original grid checks; no joint optimization or strict replay.

Local evidence: `tmp/expanded-qual-x25`, `tmp/ab-grid-dec21`,
`tmp/arg-followup-01`, `tmp/double-grid-dec21`, `tmp/support-first-dec21-01`,
`tmp/glh-correction-dec21-0{1,2}`, `tmp/retry-{1pht,2lyz}-dec21-0{1,2}`.
