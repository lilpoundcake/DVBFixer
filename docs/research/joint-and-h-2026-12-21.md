# Joint side-chain selection, hydrogen repeatability and ARG coverage

Private follow-up to the [transfer tests](reconstruction-followup-2026-12-21.md)
at `46ac801`. These panels have been studied previously. Repeated H runs,
different masks and different preparations of a deposit are correlated.
No new deposit-level qualification is claimed.

## ARG: availability vs selection

On the earlier eight ARG sites and the ten transfer sites, none of the 18
saved results per arm was within 1 Å for shared, legacy or guarded. Their
respective median symmetry-aware errors were 3.462, 3.576 and 3.217 Å.

`scripts.probe_arg_coverage` uses the masked after-CB inputs and checks the
grid start against the previously saved heavy atoms. It considers 729
proposals per site: 81 base rotations, each with eight single-axis offsets.
Local heavy geometry is checked before crystal images of the fixed environment
and of the proposed side chain. The two shortlists use the same eligible
poses and pairwise weights `exp(−(d/1 Å)³)` with NH1/NH2 equivalence.
One takes the nine highest row sums. The other starts at the same maximum
and adds the pose with the largest increase in the sum of best similarities
to the current list. Ties use grid order. The lists are frozen before
loading parent coordinates for scoring.

Reproduce from retained runs:

```sh
python -m scripts.probe_arg_coverage tmp/arg-coverage-01 \
  tmp/holdout-dec21-new/panel tmp/crystal-holdout-01 \
  tmp/expanded-qual-x25/panel tmp/expanded-qual-x25/grid \
  tmp/ab-grid-dec21/panel tmp/ab-grid-dec21/grid
```

Best RMSD in a set is a retrospective upper bound on attainable accuracy.
It requires access to the hidden coordinates and gives no guarantee of
correct selection or acceptance after adding H.

[Coverage by case](joint-arg-coverage-2026-12-21.csv):

| Set | Cases containing an RMSD ≤1 Å pose / 18 | Median best RMSD, Å |
|---|---:|---:|
| Full grid | 13 | 0.850 |
| Local geometry | 13 | 0.850 |
| Plus crystal images | 12 | 0.875 |
| Highest support, up to nine | 3 | 1.391 |
| Marginal coverage, up to nine | 5 | 1.395 |
| First by either rule | 0 | 2.974 |

Marginal coverage recovered 1A32 ARG6 (0.301 Å vs best 4.373 Å in the
ordinary shortlist) but both lists missed 1A8Q ARG6 (0.405 Å available,
4.161 Å retained). Of the ten transfer cases both lists captured two.
An added retrospective control computed the exact probability of at least
one hit in a uniform sample of the same size without replacement from
image-clear indices. Summed expectation: 2.88 cases, 1.47 on transfer.
Replay in `tmp/arg-coverage-02` produced identical blind indices. These
results provide little evidence for better ranking on new parents.

## Joint choice on eight double masks

`python -m scripts.probe_joint_dec21 freeze`, then `prepare`, then `score`
uses the saved double-mask plan and single-site seeds under
`tmp/double-grid-dec21`. Retain up to 32 high-support candidates per site.
Compute each pair's minimum tail-to-tail distance minus the two van der
Waals radii plus 0.9 Å. Reject nonpositive margins. Rank by the product
of supports times that margin divided by 0.9 Å (factor capped at one).
Take the first pair passing the joint heavy crystal-image check. Assemble
both poses, run one preparation per case, and retain every failure.

[Paired results](joint-pairs-2026-12-21.csv), including cross-site contacts
and output digests. Joint passed 5/8, crystal 5/8, support 3/8, shared 4/8,
legacy 0/8. Joint median RMSD across eight was 1.656 Å (1.546 Å among
five passes), with one passing hit. On the four mutual passes against
crystal there were two improvements and two ties. A gain on 1LVE coincided
with losing 1A32 to a new HG2–H contact between residues 5 and 6.
1ALB and 1MOL failed local clashes. Different H runs limit attribution of
acceptance changes to heavy selection. See `tmp/joint-dec21/`.

The independent critic reproduced [all 16 seeds](joint-seeds-2026-12-21.csv),
[the original indices](joint-replay-2026-12-21.csv), staged files, 32 saved
output hashes and complete heavy bond graphs. A frozen crystal → support →
shared order admitted 7/8 (five crystal, two shared; median 2.212 Å).
1LVE alone failed: a water-H clash for crystal and symmetry clashes in both
alternatives. Joint recovered 1LVE. On four mutual passes joint improved
two and tied two. This fallback uses multiple saved preparations, while joint
had one attempt. Combining both retrospectively would cover all eight;
this is not an independently tested selection rule.

[Per-site RMSD](joint-sites-2026-12-21.csv) distinguishes 1TIG's only
passing pair within 1 Å from two individual hits. The frozen fallback had
0.947 Å pooled but 1.055/0.824 Å per site. Joint and standalone support
both reached 0.905/0.824 Å (pooled 0.865). Both primary seed attempts on
1TIG refused invalid water occupancy and used the joint-template fallback.
The 1BFG and 1LVE masks retained REMARK 500 angle annotations about hidden
atoms; the ranking code did not use them. Exclude such annotations from
future proposal inputs while retaining the original deposit for audit.

## Hydrogen reproducibility

`python -m scripts.probe_h_repeat_dec21 launch tmp/h-repeat-dec21` and
`report` use three fixed heavy structures, three fresh processes per
condition. The fixed condition sets Python random, NumPy and PYTHONHASHSEED
to 20261221. OpenMM platform selection is unchanged.
[Summary](joint-h-summary-2026-12-21.csv), [runs](joint-h-runs-2026-12-21.csv)
and [pairwise displacements](joint-h-pairs-2026-12-21.csv).

All 18 preserved heavy coordinates, elements and ownership. Median pairwise
H RMS displacement within each condition (ordinary → fixed, Å) fell from
1.032 to 0.192 for 2LYZ A68, 1.065 to 0.259 for A114 and 1.109 to 0.016
for 1A32 A4. Exact H names were compared without fitting or symmetry
permutation. Full passes changed 1→3, 1→0 and 3→3 respectively out of
three. Some failures were distant H distortions. Fixed seeds did not
eliminate coordinate variation; the source remains unresolved.

The retrospective [permutation check](joint-h-permutation-2026-12-21.csv)
(`permutation` subcommand) minimizes summed squared displacements by matching
H attached to the same parent with the Hungarian algorithm. This permits even
chemically distinguishable sibling permutations and gives a lower bound.
The three medians remain 0.468→0.122, 0.463→0.135 and 0.277→0.016 Å.
Hydrogen relabeling alone cannot explain the spread.

## Independent transfer audit

The [49-mask replay](joint-transfer-audit-2026-12-21.csv) reuses the saved
selections. [Paired sensitivity](joint-transfer-summary-2026-12-21.csv)
includes literal metadata (`both`), declared variants (`override`) and
hypothetical fixed costs for refusals (`penalty`, based on literal admission).
The literal legacy failure rate reflects a representation difference:
all 2,571 mismatched residue labels (2,567 H and four heavy atoms) are
explained by exact variant overrides. `scripts.probe_variant_ownership`
uses the shared variant map on an in-memory copy, checking the declared
variant at the exact chain, number and insertion code, then rechecks
identity, uniqueness and element. [Sidecar checks](joint-variants-2026-12-21.csv)
cover all 49 singles and eight doubles. No saved record was rewritten.
Matching metadata does not admit GLH under a GLU geometry policy.

Strict selection passed 44/49 with nine hits, shared 38/49 with six.
Legacy passed four after accounting for variant labels, with no hits.
Against shared the mean paired error change was −0.212 Å on 44 paired
outputs, but −0.013 Å on 38 mutual passes (11 wins, nine ties, 18 losses;
medians 2.125 vs 2.079 Å). Six additional passes explain 94.7% of the
aggregate reduction; none reached 1 Å. Omitting one parent at a time
gave changes from −0.089 to +0.077 Å. The four mutual legacy passes
split two wins each. The strongest evidence is for coverage. A general
gain in coordinate accuracy remains unproven.
