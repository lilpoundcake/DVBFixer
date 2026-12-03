# One primary prediction with up to two labeled alternatives

Private prospective study, no change to default or public output. Screen the
first interior PHE/TYR/TRP of the first ATOM chain in eight full RCSB sources.
Enroll all eight admitted sites: 1PYP A/PHE29, TYR2, TRP52; 1B0O PHE82,
TYR20, TRP19; 1TRI PHE28, TYR101 (exact chain IDs in the pinned ledger).
Other screens: 1ALC/1TLD/1GKY unresolved connections, 1CRB nonidentity link
symmetry, 7RSA alternate locations or absent TRP, 1TRI TRP broken/ambiguous
ports. No outcome-based replacement. 1ALC transport timeout was recovered
before enrollment; its original scientific input was not modified.

Use the whole-sidechain masks, geometric starts with the existing six ring
angles, no placement optimization and no post-selection name exchange.
Keep the frozen overlap+χ winner as primary. In score order add (if present)
one other named χ2 orientation in the same χ1 family and one pose in a
different χ1 family. Quantize seeded torsions to nearest 30° modulo 360°
for this classification only. Do not fill missing roles with duplicates.
A named phenyl flip can represent an alternative assignment of a similar
geometry; never claim all alternatives are physically distinct conformers.
Use only already accepted raw/rounded geometry. Bind labels, coordinate
payloads, pool digests and plain top-three score controls before reference
access. Report strict rounded exact-name RMSD of the primary and each
alternative, plus the best returned and best plain top-three as retrospective
upper bounds on coverage only. No reference-based choice or confidence score.

### Historical controls (not prospective evidence)

The frozen role rule recovers both motivating examples in the earlier pools:
1HNG TRP7 has 3.630 Å primary and 0.201 Å best returned; 2LZM TYR18 has
5.342 Å primary and 1.944 Å best returned. The latter was missing from
the plain top three. Seven of ten original control sites and four of twelve
packing sites had a closer returned alternative. Median primary/best returned
was 1.846/0.595 Å and 0.869/0.722 Å respectively. These controls reuse the
very pools that motivated the two roles; they do not establish transfer.
Historical `complete.json` pins: control
`39d67436d4b66003f0dfe90495ba4f6b0535dbd7269d139cf274a61d640784eb`,
packing `06ed0e924122c124267e208b0dbe7df3befd2835cc3a481b022f07ede6ec74f8`.

### Prospective result

The frozen run (`7f85dd3`) returned three accepted poses for each of the
eight enrolled sites (8/24 screened). Exact-name, fixed-frame rounded RMSD
in Å, on generated atoms only:

| Site (all chain A) | Primary | Other χ2 | Other χ1 | Best plain top three |
|---|---:|---:|---:|---:|
| 1B0O PHE82 | 1.817 | 0.367 | 3.186 | 0.367 |
| 1B0O TRP19 | 0.654 | 1.227 | 3.935 | 0.654 |
| 1B0O TYR20 | 1.727 | 0.523 | 5.589 | 0.523 |
| 1PYP PHE29 | 1.549 | 0.964 | 4.871 | 0.964 |
| 1PYP TRP52 | 0.658 | 3.858 | 5.456 | 0.658 |
| 1PYP TYR2 | 4.311 | 4.251 | 2.277 | 4.251 |
| 1TRI PHE28 | 1.731 | 0.813 | 4.824 | 0.813 |
| 1TRI TYR101 | 1.755 | 0.953 | 5.603 | 0.953 |

Primary median: 1.729 Å. Six of eight sets contained a closer pose; median
best returned: 0.736 Å, the same as the plain top-three control. The different
χ1 alternative improved coverage over that control only at 1PYP TYR2 and
still had 2.277 Å error. Primary remained best for both TRP sites.
`pose-alternatives-01/complete.json`:
`2317f7a9a5dd09aae7cf8842b766350a9fed0b1196825717c920c249ee89bcc0`.

Constructor-free readback verified all eight role sets, per-role payloads,
raw and rounded transport/shape/geometry, and strict RMSDs. All 1,230
non-slow chemical reconstruction tests passed.

**What changed physically?** A secondary readback measured the distance
from each returned pose to its primary, with and without the coupled
PHE/TYR CD/CE exchange. For all six phenyl sites the other-χ2 pose was
1.696–1.809 Å away by exact names but only 0.0013–0.0017 Å after allowing
the exchange. Thus five of the six strict improvements primarily covered
alternate names, not another ring plane. The other-χ1 result at 1PYP TYR2
improved even with phenyl symmetry (4.251 → 2.277 Å). No TRP exchange
was allowed. Diagnostic pin: `c7df9af914f1a2f299c8c351df7ec37f40d1edfe7da616c9ce21f31d647c7fc2`.

**Retrospective slot tradeoff, same sealed pool.** Require the same-family
alternative to have a different χ2 bin *modulo 180°* for PHE/TYR only;
retain the ranking, primary and other-family alternative. On these eight
sites this loses exact-name coverage at the same five phenyl sites. But
it includes closer physical planes at 1PYP PHE29 (symmetry-minimum best
0.964 → 0.565 Å) and 1TRI PHE28 (0.813 → 0.479 Å). These are best-of-set
diagnostics, not changes to any original prediction. The prospective role
policy remains unchanged. `pose-alternatives-plane-diagnostic-01/complete.json`:
`6236f85cbc95f2d656ace47acbf8c1a705c8aebd4e5fb83e30d07a407668badd`.

### Physical-pose policy (private experiment, `95e4a4c`)

Count one phenyl geometry once. On these discrete geometric starts only,
classify PHE/TYR χ2 modulo 180° and TRP χ2 modulo 360°. Leave χ1, the
primary selection and actual coordinates/names unchanged. The coupled
CD1/CD2 and CE1/CE2 naming permutation is bundle metadata, not a pose.
The exact-name endpoint still uses unchanged deposited names. The original
named-flip bundles retain their historical interpretation.

Read-only replay of the same pools returned eight sets (24 original screens);
primary median remained 1.729 Å and best-of-set **exact-name** median was
1.593 Å. This is the expected cost of no longer spending a geometric slot
on the other naming assignment, not a change to the primary prediction.
Replay pin: `d18bd365cbda517c9e4c1fed8d3fd6602365c923bf126b8a05bfdf798b9c5f23`.

The separate prospective screen admitted **0/15** first-chain PHE/TYR/TRP
targets across 1RTP, 1LMB, 1CSE, 1L58 and 2PTN. 1RTP had fractional
context or absent targets; the first ATOM chain of 1LMB had no interior
target; 1CSE and 2PTN failed occupancy validation; 1L58 had unresolved
connection chemistry. No source was simplified and no chain/site substituted.
There is **no prospective accuracy estimate** from this series.
Screen run pin: `f113824fd2106b9995cc50cbce58405c2933d43349f18a649ba4c20844bc313a`.

### Independent physical-pose series 02

Before downloading sources, fix the panel to 1TEN, 1FNA, 1TTF and 1TIT,
first interior PHE/TYR/TRP of the first ATOM chain (12 screens). These
domain structures are not twelve independent folds. Keep all source records
and refusals; no substitutions. Reuse the physical ring-plane policy and
all placement, admission and ranking settings. Lock primary, alternatives
and plain top three before scoring. Report primary and best returned
exact-name RMSD, then separately compare the symmetry-aware RMSD of the
primary, best returned and closest accepted pool member at each site.
The last two are oracle bounds, not predictions. This comparison separates
an inadequate pool from a selection loss without changing the model.

Preflight: **0/12 admitted**, so no candidate generation or RMSD measurement.
1TEN required explicit alternate-location selection; 1FNA and 1TIT failed
target measured-hydrogen admission; 1TTF was refused as multi-model. These
are the reported preflight reasons, not an exhaustive diagnosis of each PDB.
No chains, models or records were changed. Source ledger
`physical-alternatives-sources-02/final.json`:
`87d0437a7709b7215ac0359fbf772bb5d28d8e1520a57805dc2bd0fabda6b800`.

Separate retrospective calculation on the eight already sealed historical
sets: median symmetry-aware primary / best returned / best eligible pool
RMSD was 0.736 / 0.610 / 0.570 Å. 1PYP PHE29 shows a ranking loss
(0.964 / 0.565 / 0.264 Å); 1PYP TYR2 shows *both* a ranking loss and a
sampling limitation (4.251 / 2.277 / 2.199 Å). Reordering that pool alone
cannot yield an accurate TYR2 sidechain. None of these oracle scores were
used to change selection. `physical-alternatives-historical-pool-bound-01`
pin `5da7e26a6c97802832bc467c4cb97d43a9c06b4c6235e90c861ab8cb6c120e90`.

### Compatibility-catalog series 03

Use the five structures previously admitted by the source-only phenyl naming
screen (1ROP, 2RN2, 1RIS, 1RBP, 1UBI), irrespective of their scores. In each
original first chain screen the **second** interior occurrence in file order
of each of PHE/TYR/TRP: 15 slots, no substitution for an absent/refused site.
Hold out the whole sidechain. These are new sites in known structures, not
new folds. Apply the series-02 pool, role rules and endpoints unchanged.
Bind all choices before reference scoring; compare the paired differences
primary minus best returned and primary minus best eligible with symmetry.

Preflight ledger SHA-256:
`67d42da5410fff048cfe1d30350c79cd27f10a61e968cb5fb89a6a1a2183cca4`.
Eight sites admitted: 1RBP PHE15/TYR90/TRP67, 1RIS TYR33, 1UBI PHE45,
2RN2 PHE35/TYR28/TRP85. The other seven slots had no second interior
occurrence. All five catalog proteins are retained in the denominator,
including 1ROP with no enrolled sites.

All eight admitted sites scored (554 eligible candidates across eight
separate pools; not independent samples). Primary / best returned / best
plain top-three **exact-name** median RMSD: 1.560 / 0.916 / 0.824 Å.
A returned alternative had a lower exact-name RMSD on four sites. The
different-family option at 1RBP TRP67 scored 1.605 Å against primary
3.928 Å and best plain top-three 3.781 Å. At 1RIS TYR33 the primary was
already best among the returned roles (2.055 Å), while the plain top three
contained a 1.515 Å pose. Neither shortlist dominates the other.
`physical-alternatives-03/complete.json`:
`1f1e4591ab310153beac1a9219ff92dea00501679435fcda5cf7ca499f6601e2`.

All 554 accepted rows were scored after the role lock. Symmetry-aware median
primary / best returned / best eligible: **0.824 / 0.824 / 0.816 Å**. Median
paired primary-to-returned and primary-to-pool differences: 0.054 and
0.061 Å. At all eight sites the best returned was within 0.015 Å of the
full-pool bound. This is coverage, not achieved primary accuracy. At 1RBP
TRP67 the bound is still 1.605 Å; post-hoc χ1 for primary / best / deposited
was +180° / −60° / −95.5°. At 1RIS TYR33 even the closest pose remained
1.406 Å. Do not infer universal ranking or sampling dominance from medians.
Pool-bound and secondary dihedral pins:
`577c5a7c071494337687a2db779c0d611236476fa6a88f75455b9558deadc8e6`,
`bb1b2c39e4c2ae1204f3d808c5a0db91d7d62f9b3065b6e74a4fc2701bc2efa1`.

**Separate fixed-role local search.** Apply the earlier χ1 offsets
(0, ±15, ±30°) separately to every locked returned role at all eight sites.
No new role selection: select within each role using frozen overlap+χ.
Keep zero-offset controls, unchanged names and all geometry filters. Lock
the 24 role selections before scoring. Report exact-name and symmetry-aware
accuracy of the selected primary, best selected role, and best accepted
local sample (oracle). These are new local searches on known sites.

All 24 searches completed; 114/120 candidates were eligible. Re-read all
120 labels, verified the offsets, zero-offset coordinate identity, choices
and scores. Physical primary median 0.824 → 0.703 Å; best returned median
0.824 → 0.535 Å. Three site-level best-returned values improved, one
worsened, four unchanged. Example: 1RIS TYR33 1.406 → 0.380 Å, whereas
2RN2 TYR28 1.027 → 1.360 Å despite retaining its original candidate.
Exact-name primary median 1.560 → 1.527 Å; exact-name best returned median
0.916 → 0.685 Å. `physical-alternatives-local-03` pin
`c64b2965a2feaefe1c576987ffded281d74495a3cabd85987b96ae81458093d2`.

Transfer control, frozen before dispatch: repeat the identical per-role
search on every role of the eight-site physical replay from the other three
structures. These sites were scored before; this tests transfer of the local
search, not an entirely new cohort. No pooling with the catalog series.

The transfer run completed all 24 role searches; 114/120 candidates were
eligible. Readback reproduced all offsets, exact zero-offset controls,
role decisions and RMSDs. With symmetry, primary median RMSD went from
0.736 to 0.769 Å. For the best of the three returned roles the median
went from 0.610 to 0.607 Å (two sites improved, three worsened, three
unchanged). The best eligible local sample had median 0.516 Å, an oracle
bound only. With exact names, primary median was 1.729 → 1.724 Å and best
returned was 1.593 → 1.603 Å.

1PYP TYR2 demonstrates a real sampling gain: best returned physical RMSD
2.277 → 0.738 Å, below the original full-pool bound of 2.199 Å. For 1TRI
TYR101 the old best returned was 0.952 Å, the local pool included 0.809 Å,
but the new best returned was 1.541 Å. Thus keeping the original candidate
in the pool did not protect its accuracy when re-ranking. Finer χ1 sampling
can help; the current selector did not reliably turn this into better
primary predictions across structures. Keep it research-only.
`physical-alternatives-local-transfer-01/complete.json`:
`daae637e21494cd00f7ca66eda0cecdbfe5d1e9d9356c877c4a44f018d8f5417`.

**Fixed agreement test, previously evaluated sites only.** Reuse the two
sealed sets of 24 role-local decisions. Instead of ranking the entire pool
by the attractive term, compare only the frozen local winner to that role's
original pose. Accept the displacement only if the existing external
heavy-atom contact well is strictly lower; ties keep the original. No new
parameters, no training or cutoff. Freeze both cohorts' decisions before
reference access. Compare to original and unguarded local, with primary and
best-returned, exact-name and symmetry-aware endpoints reported separately.

The veto retained the original in three of 16 proposed catalog changes and
three of 17 transfer changes. On catalog it changed no primary or best-of-set
RMSD. On transfer it restored both 1B0O TYR20 and 1TRI TYR101 primary
accuracy, but primary physical median remained 0.769 Å (original 0.736 Å).
Best-returned physical median 0.607 → 0.590 Å. Do not select by these
post-hoc examples. Pin `e156b5c871d58f864000652a554c0f6574f5a23461799ec1a4f8dff6bd030506`.

**New-site primary prediction test.** Before screening, freeze the four
structures of the earlier packing panel, 1GCS/1HNG/1REI/2CPL. Use the
second interior occurrence per PHE/TYR/TRP in each original first chain
(12 slots, retain absences). Evaluate whole sidechains with the six-angle
geometric pool. No alternatives here: compare just original primary, its
frozen role-local refinement, and the same contact-well veto. Lock all
decisions before scoring exact-name and symmetry-aware RMSD. Same source
structures as the earlier packing study, different sites; no replacements.

All ten admitted sites scored; 1REI and 2CPL had no second interior TRP.
All 50 local candidates were eligible. Against original, unguarded local
improved/worsened/tied 5/3/2 and guarded 3/2/5 for both endpoints. Median
physical RMSD (original/local/guarded) 1.057/0.635/1.013 Å; median paired
change relative to original −0.155 Å local and 0.000 Å guarded. Exact-name
medians were 1.549/1.711/1.419 Å (paired changes −0.048/0.000 Å). A change
in the median across sites is not the median of within-site changes.

Of eight displacements proposed, the guard vetoed three: it prevented the
1HNG PHE42 loss (1.092 → 1.808 Å) but discarded improvements for 1GCS PHE11
(1.133 → 0.417 Å) and 1HNG TRP32 (1.039 → 0.442 Å). It accepted the
2CPL TYR79 loss (0.675 → 2.163 Å). A post-decision check found a 0.565 Å
candidate at +15° in that same pool; both criteria favored −30°. Thus the
prior two rescued examples did not establish a reliable acceptance rule.
Do not install this veto or change the default ranking.

Source ledger `9760d24d8bd0a1d1190d1b8ac422179f590032b9db43139283162ead254ceacd`;
`physical-primary-04/complete.json`
`3b8432074f107f789b746aad88fca11252a047e5af5e7fd57db2edcbaa1dbbe7`;
separate diagnostic `physical-primary-local-bound-04/complete.json`
`7ee459a94d65a557cc5bcf0f4303af39d33c50e0fb797892efa211c4c39aa4bb`.

**Separate within-family backbone-prior diagnostic.** All three primary
comparisons (8/8/10 scored sites) are retrospective. Compare only original
and frozen local χ1. Use the installed research-only PyRosetta database,
observed φ/ψ and original family. Marginalize positive sample probabilities
within that family to a circular mean χ1. Keep local only when it remains
in the family and is strictly closer to the mean; keep original on ties.
No fit, native angle, χ2 input, contact veto or new geometry. Lock all
choices before scoring. Return only ordinal decisions, no library tables.

The family-mean veto was too conservative on these starts. It retained the
original on all ten series-04 sites, blocking all eight changes (five physical
gains and three losses). On catalog it kept only one change (beneficial);
on transfer it kept one (physically worse despite a better exact-name score).
No evidence for using it as a decision rule. Pin
`aa11d6e4ef3ad0c3bd92a681a03fd2a8f5fad5bfa76856a752758cc2d6f8db82`.

**Midpoint control** (same 26 primaries, retrospective). The local choice
suggests a direction but may overshoot. Instead of another veto, construct
one pose at half the selected signed χ1 displacement (including zero).
Keep χ2, backbone and ring body fixed. Use the same geometry gates;
retain failures with no retry. Do not rank the midpoint against its endpoints
or tune the fraction. Compare original/full/midpoint exact and physical RMSD.

All 26 fixed midpoints passed. Physical medians (original/full/midpoint):
catalog 0.824/0.703/0.876 Å, transfer 0.736/0.769/0.715 Å, series-04
1.057/0.635/0.719 Å. Exact medians: 1.560/1.527/1.502,
1.729/1.724/1.688, 1.549/1.711/1.580 Å. At 2CPL TYR79 the half-step
reduced the damage (1.393 vs 2.163 Å), but remained worse than original
(0.675 Å). Neither a conservative veto nor a half-step universally solves
wrong-direction selection. Midpoint pin:
`c3e2b8e24b31fb126389e3781c2fe66cbc9b1fea0b21e2be86903f5d1a4ff702`.

**Prospective midpoint transfer, series 05**: use all three previously
admitted pose-alternatives structures (1B0O, 1PYP, 1TRI), second interior
PHE/TYR/TRP in each original first chain, nine slots with no replacement.
Same source-only enrollment and whole-sidechain masks. Test original/full/
fixed half-step primary, no prior or packing veto. Independently audit
midpoints; keep refusals in denominators. Lock all arms before held-out
scoring. Sites are new to this comparison; structures are not.

**Separate post-decision series-04 bound, not a selector.** Hold the
original primary, CB and ring geometry fixed and permit continuous rotation
about CA→CB over [−30°, +30°]. For each permitted name assignment minimize
the raw generated-atom squared error analytically: the angle-dependent dot
product is `A cos(t) + B sin(t)` for the radial component and its tangent.
Clamp the principal `atan2(B,A)` to the interval. Use the smaller physical
RMSD across the two coupled phenyl assignments; no TRP exchange. No clash
filter on the oracle: this is a lower bound, not necessarily an eligible
structure. Independently reproduced every saved raw offset by rigid rotation.

The median within-site gap between the best eligible 15° grid point and the
continuous bound was 0.095 Å. For 2CPL TYR79 the best angle was **+9.0°**
(0.457 Å), whereas the local selector chose **−30°**. Halving the latter
cannot repair its sign. For 1GCS TRP68, even the best continuous local χ1
was **2.424 Å**; the closest already eligible original coarse-pool pose was
**1.414 Å**, from a different χ1 family. Conversely for 1GCS PHE11 the
continuous bound was 0.154 Å vs the best sampled local 0.387 Å. Do not
attribute all remaining error to grid spacing.
Raw local and rounded coarse-pool diagnostic pins:
`d4d5bf7041c6a7fbc870bb7ec6ddca56b528137992c42480321f5baa6332e046`,
`e8bc8f752c613fe6922c0f8474540104dfacb0a07d821fe8523511caf6aabe45`.

**Series 05 outcome.** All nine sites scored all three arms. Original /
full / midpoint median symmetry-aware RMSD: **1.048/0.779/0.779 Å**;
exact-name medians **1.711/1.711/1.711 Å**. Only three local choices moved.
Both steps improved all three over original, but midpoint beat full only at
1B0O PHE105 (0.547 vs 0.691 Å). Full was better at 1B0O TRP61 (0.175 vs
0.620 Å) and 1PYP PHE43 (0.479 vs 0.600 Å). No blanket damping policy.
`physical-primary-05` pin
`1075e7479e71b89a8e2f5516a36c8936c51116cc8663f35ba7defa944e19ff16`.

The continuous local χ1 bound was a median 0.022 Å closer than the best
eligible local grid point. Two unchanged TRPs cannot be accurately recovered
by finer local χ1: 1TRI TRP90 lower bound 3.478 Å, 1PYP TRP99 2.607 Å.
In their original coarse pools, however, eligible poses at 1.417 and 1.824 Å
respectively had the **same χ1 as the primary** and different χ2.
At 1TRI TRP90, primary/best/reference χ2 were −90°/+60°/+68.1°; at 1PYP
TRP99, −90°/+30°/+78.2°. This is a different failure from the wrong-χ1-family
1GCS TRP68. Continuous/coarse diagnostic pins
`aff788d786d3e322e5e6fd280adde168d2af0c691d3f1ebd46401b2acf7698cb`,
`4706ad73458691e52f1bd8b61297095a9d976658fd20a74198edf1764f3d38e0`.

**Fixed-family TRP χ2 diagnostic.** Retrospective, all TRPs in the sealed
pose-alternatives-01 and physical 03/04/05 coarse pools. Keep the primary
χ1 exactly (canonicalize constructor angles to their 30° grid, reject drift
above 1e-8°); use the full 360° for indole. Within the original library
χ1 well at observed φ/ψ, use the mass (`sample.probability()`) of the
half-open circular nonrotameric interval containing each candidate χ2.
This ranks bin mass, not probability density. Choose by ordinal bin rank
then frozen overlap+χ/objective/movement/label. No affinity term, threshold,
changed atoms, held-out angles or family switching. Check the installed
research revision and binary, return only candidate ranks, and keep refusals.

Nine scored sites and eleven earlier screening exclusions. Two RMSDs improved,
four worsened, three unchanged. Original / prior-ranked / closest eligible
same-χ1 median: 1.340 / 2.698 / 1.134 Å. 1TRI TRP90 reached the closest
available same-family pose (4.311 → 1.417 Å); 1PYP TRP99 stayed at 2.735 Å,
and 1PYP TRP52 worsened from 0.658 to 3.714 Å. Do not prioritize library
bin mass over retained-context ranking. All 190 candidate ranks reproduced
under periodic angle shifts. The initial local API query was refused before
decisions because χ1=300° was outside its signed input range. The corrected
call uses its equivalent −60° with byte-identical input queries; both run
directories remain retained. Completed `trp-chi2-choice-02` pin:
`1546b1545943f38341665417496535fafed89e1ea8b10e3a19f005e3d569a4db`.

**Fixed indole donor geometry control, retrospective.** Same nine TRPs plus
the four earlier packing TRPs as a separate transfer panel. Keep original
χ1 and eligibility. Put a virtual H at 1 Å on the outward NE1 bisector
between CD1/CE2; count only external canonical protein backbone O with fixed
unit-occupancy C and O. Prefer any H···O <2.5 Å and N–H···O >120° over
none; retain frozen ordering within each class. No pose translation, new H
output, water/sidechain inference or energy interpretation. Bind choices
before measuring RMSD and checking whether the deposited indole satisfies
the same geometric criterion. This does not assign hydrogen bonds.

On the nine-site panel the contact preference changed three stored poses:
two physical RMSDs fell (1GCS TRP68 2.463 → 2.363 Å, 1PYP TRP99
2.735 → 2.228 Å) and one rose (1HNG TRP32 1.039 → 1.714 Å). Neither
improved site had this contact in the deposited geometry. The worsened
1HNG pose *did* identify the deposited carbonyl partner. For 1TRI TRP90
no eligible same-family candidate met the criterion, so it could not help.
On the separate four packing TRPs one changed: 1GCS TRP42 worsened
0.682 → 1.063 Å despite recovering the deposited partner. Across both
panels the selected pose matched all
three native-positive partners, yet two of those poses worsened. Partner
identity is insufficient to identify the best whole-ring geometry.
Post-hoc local search at 1HNG TRP32 found a −15° χ1 pose with the same
partner and 0.442 Å RMSD, without changing the original χ2. Keep the
contact as a diagnostic only. `trp-donor-01` pin
`6343d6a1d3e6f93f376ec3ecf9ad45bfee39abbb0b596ec2607d4f330faa0329`;
local readback `0fdba240caa74fd1c6aae3fb835db47fde155dafd664c968fbf91ae5f8313f9e`.

**Joint indole search, fixed before dispatch.** On the same nine and four
sites (report separately), take the frozen primary and, when available, the
highest frozen-ranked accepted equal-χ1/opposite-χ2 orientation. No substitute
for an absent partner. Around each seed use the Cartesian product of χ1
and ring offsets {0,−15,+15}°. Preserve the two zero-offset controls;
rank all eligible rows by unchanged overlap+χ, with no prior or virtual donor
preference. Report primary, achieved selection and oracle best separately.
Retain raw/rounded geometry refusals. These are new poses on old sites.

**Prospective joint-search replication, fixed before preflight.** Screen the
second interior TRP in the original first chain of each of the five admitted
structures in the independent TRP catalog: 1IGD, 1LZ1, 1LZA, 1SHG, 2LZM.
No occurrence substitution or chain editing. The two lysozyme entries are
related. Where admitted, regenerate the six-angle coarse pool, lock its
original primary, then apply exactly the above opposed-seed joint search.
Lock all decisions before exact-name RMSD scoring. Report the two candidate
sets separately: the closest eligible coarse pose and the closest joint
pose are diagnostics, neither is an achieved prediction. No donor or prior
preference; retain all five slots.

The historical nine-site joint run improved six selections, worsened one
and left two unchanged. Original / selected / best eligible medians:
1.340 / 0.809 / 0.809 Å. For the four packing TRPs: one improvement, one
loss, two unchanged; medians 0.852 / 0.583 / 0.327 Å. A matching median
does not imply that individual predictions reached the bound. E.g. 1TRI
TRP90 remained 4.311 Å with a 0.948 Å candidate, and 1HNG TRP7 remained
3.630 Å with a 0.201 Å candidate. Readback reproduced offsets, original
poses, selected labels and RMSDs; 228 of 234 candidates were eligible.
`indole-joint-01` pin `346384170ab69e84b1acb8707ca10cf34f6d83e0ce92a85556a26289d4636967`.

Separate read-only component diagnostic: intersect the frozen order with
primary-only or both seeds, then zero, χ1-only, χ2-only or joint offsets.
Record selected and closest eligible RMSDs separately. No changes to the
registered comparison or the number of predictions.

On the nine initial sites, selected medians for both seeds were 1.340 Å at
zero offset, 1.190 Å with χ1 only, 1.145 Å with χ2 only, and 0.809 Å
jointly. The opposed seed changed the joint winner only for 1PYP TRP99
(2.735 → 1.141 Å). It did not change any joint winner among the separate
four packing sites. Historical ablation pin:
`4f9ebc34fea4bd56958da28447279aee1d8b047c1bb8371ccb2c675cbf63d95a`.

The new-site replication admitted four of five slots; 1IGD had no second
interior TRP. Both seeds existed at all four sites; 69/72 joint candidates
passed. Independent readback verified all offsets, seed identity, eligibility,
rankings and RMSDs. Exact-name fixed-frame RMSD (Å):

| Site | Original primary | Selected joint | Closest coarse | Closest joint |
|---|---:|---:|---:|---:|
| 1LZ1 TRP34 | 0.894 | 0.898 | 0.894 | 0.440 |
| 1LZA TRP62 | 1.091 | 3.117 | 0.981 | 0.562 |
| 1SHG TRP42 | 0.817 | 0.455 | 0.817 | 0.245 |
| 2LZM TRP138 | 0.629 | 0.629 | 0.629 | 0.441 |

The joint pool contained a closer pose at every site, but only one selected
pose improved. At 1LZA a +15° ring offset on the opposed seed displaced
the original; without the opposed seed the joint winner stayed original.
At 1LZ1 adding χ2 displaced an accurate χ1-only selection (0.440 Å).
These read-only contrasts support new pose generation but not replacement
of the primary. Replication/ablation pins:
`440075861862c93486eaada8ebbf474182d3fd7624fbdd2369adf9ee84418c26`,
`7a24acf7d76150df2b7ccfbdeaa33b8d6fa9f59ca35935e7361234bd03bde5b7`.

**Separate retained-primary readback:** evaluate the previously approved
one-primary/two-alternative format on the sealed joint pools. Always
return the original primary; optionally add the frozen local winner from
each seed, omitting a winner identical to a returned rounded pose. Do not
backfill or choose by reference. Report actual pose count, original RMSD
and best returned vs full-pool bound for each of the three panels.

The retained-primary sets had two or three distinct rounded poses at every
site. They contained a closer pose at 7/9 initial, 2/4 packing and 1/4 new
sites. Median original / best returned / closest eligible joint RMSDs:
1.340/0.809/0.809 Å, 0.852/0.327/0.327 Å and 0.856/0.762/0.441 Å,
respectively. Retaining primary prevented the 1LZA regression but did not
include its 0.562 Å pose; only 1SHG improved coverage on the new panel.
These are coverage comparisons, not improved primary predictions.
Pins: `23955c50d889276ba1b1838f9bea85e5b205b90b3e7e65f0579618ccda562c70`,
`2824e64c0bd3d6562a742c6092cb9f6e5f195b371e6e0da019b2af57c88945d3`.

**Independent template as a selector, frozen retrospective comparison.**
Use all nine original, four packing and four replication TRPs, reported
separately. Give the existing seeded PDBFixer heavy-only Reference baseline
the exact masked source; reuse its sealed results for the four packing sites.
For a bound `coordinates-proposed` return, choose the accepted joint pose
closest in raw fixed-frame exact-name RMSD to the raw template, with frozen
overlap+χ/objective/movement/label ties. Also evaluate that rule restricted
to the retained-primary shortlist. The template supplies a ranking signal
only, never output coordinates. Report its own rounded RMSD and common
geometry separately, even for poor geometry. No template-based arm on
refusal; no retries, post-hoc replacements or public changes. Lock all
choices before reference scoring. This is not a full legacy comparison.

The template proposed coordinates for 15/17 scored sites. Two additional
TRPs (1B0O TRP61, 1PYP TRP52) were refused for D-Cα, with no template
decision. All 15 proposed templates failed the declared common rounded
geometry audit; none had a severe overlap by the separate 0.7 Å measure.
The deposited target itself passed that geometry audit on only 7/17 sites,
so failure of an ideal-geometry check alone is not evidence of a wrong pose.
Median RMSD (Å) on matched template returns only:

| Panel | Paired | Original | Frozen joint | Nearest template in pool | Nearest in shortlist | Template itself |
|---|---:|---:|---:|---:|---:|---:|
| Initial | 7/9 | 2.463 | 1.141 | 1.561 | 1.141 | 5.075 |
| Packing | 4/4 | 0.852 | 0.583 | 1.240 | 0.533 | 5.967 |
| Replication | 4/4 | 0.856 | 0.764 | 1.336 | 2.359 | 5.730 |

Nearest-template shortlist recovered 1HNG TRP7 (3.630 → 0.201 Å), but
displaced accurate 1SHG TRP42 (0.455 → 3.678 Å). No template selector
promotion. Readback reproduced candidate distances, both choices and
held-out RMSD. `indole-template-01` pin
`d7ab26364d7ff7a48675110178949ca2f4a1377df6ce4666c6930edc86cf3333`;
separate native/template geometry findings pin
`b88e1ee2bd426f8f2d2b845170ef508effa5393bdfb1f00cc091698411356b98`.

**Representative alternatives, retrospective protocol.** Use the two pinned
joint TRP pools above; retain original primary and up to one additional
accepted pose per seed. Minimize the maximum distance from a unique rounded
candidate to its nearest returned representative, then the mean distance,
then set size and frozen rank. Distances are fixed-frame exact-name RMSD
between candidates. Lock labels before held-out scoring. Report best returned
against the previous retained-primary set and full joint bound on all three
panels, with actual set sizes (the maximum budget is shared, not necessarily
the number returned). No change to primaries, no new sampling or thresholds.

All 17 sets retained the original and returned three distinct geometries.
Independent enumeration reproduced both coverage objectives at all 17 sites.
Median best-returned exact-name RMSD (Å), previous vs representative sets:
0.809 → 1.340 (initial nine), 0.327 → 0.397 (four packing), 0.762 → 0.814
(four replication). Across sites two sets got closer, nine worsened and six
tied. At 1LZA TRP62 a third pose improved coverage from 1.091 to 0.812 Å,
still short of the joint-pool bound of 0.562 Å. At 1SHG TRP42 both sets had
three poses but the geometric rule lost the 0.455 Å alternative, giving
0.817 Å. Covering the sampled geometry evenly did not generalize to covering
the deposited orientation. Keep the existing research shortlist.
`indole-coverage-01` / `02` pins:
`5360443bee44715008c11affb6b12cea7d33fa5694674bcb0c5760d640c9b22f`,
`20a7f92cd33ae1331df863c3c54f635b5c89977a70e9ab70a6cf13dc85fe21ed`.

**Attribution of joint selection error, retrospective readback.** Use the two
sealed joint pools. Before reading references, partition accepted TRP rows
by their actual primary/opposed starting orientation and record the subset
from which the frozen joint winner came. Let S be its RMSD, L the closest
eligible pose from that same start, and G the closest eligible pose in the
joint pool. S−L measures avoidable error within the chosen orientation;
L−G measures residual error requiring a change of orientation. These are
nonnegative diagnostic bounds, not deployable choices. Sum each site's
contributions then report panel means so the two contributions add to the
mean total. No new poses or reclassification of candidates by reference.

On the initial/packing/replication panels mean within-orientation gaps were
0.140/0.222/0.295 Å; mean between-orientation gaps were 0.309/0.728/0.558 Å.
In each panel the entire between-orientation gap came from a single site.
Selected / closest same start / closest overall: 1TRI TRP90
4.311/3.732/0.948 Å; packing 1HNG TRP7 3.630/3.113/0.201 Å; 1LZA TRP62
3.117/2.792/0.562 Å. A better local offset alone cannot recover these poses.
On the other 14 sites the winning seed already contained a closest pose.
Pins: `189c4c201e6c98905d7ce96e09c92d99991a5fa4e4c2263a5e2bb1813ef1b3cd`,
`535430a0d94446737a705c381c73aa11578796f1382087e6710cb5380a177fa5`.

**Paired orientation diagnostic, locked before execution.** Compare the
two starts at identical (χ1, ring) offsets eligible for both. Choose the
opposed start only if its median paired difference in frozen total score
(opposed minus primary) is negative. Otherwise keep primary, including if
no offsets pair. Within that start use its unchanged frozen local winner.
Report all sites against frozen joint selection, with no best-of-two arm
or prospective claim. This tests whether one unusually favorable local
offset, rather than a consistent orientation preference, drove the errors.

The matched comparison changed 2/17 labels: it avoided the harmful flip on
1LZA TRP62 (3.117 → 1.091 Å) but reversed a useful flip on 1PYP TRP99
(1.141 → 2.735 Å). The other 15 labels, including 1TRI TRP90 and 1HNG TRP7,
were identical. Panel medians therefore stayed 0.809/0.583/0.764 Å.
Do not substitute median paired score for the primary selector.
Pins: `b68ae2dad0771d220c01d129694a90adb37a30690e1a6909f0cd9822a75d7ac2`,
`3925ce001537ecacf8e6c36ed094afc160c17da6f556c47c681790dcacbd22a3`.

**Deposited-angle replay (diagnostic only).** Across both sealed joint TRP
pools, keep each zero-offset start's generated geometry and observed backbone.
Rotate about CB–CG and CA–CB to match deposited χ2 and χ1 without a fit.
Compare fixed-frame raw RMSD at those angles, at the same corrections clipped
independently to ±15°, and at the closest eligible local grid pose. Report
the minimum across the two starts for each diagnostic. Replay every accepted
grid point independently, require unchanged identities and check that the
unrestricted construction matches both deposited torsions. No contact or
eligibility claim for the rotated structures, no RMSD optimization: even
at the deposited angles the reconstructed anchor and internal geometry may
differ. These numbers characterize sampling; they are not predictions.

All 297 eligible raw poses reproduced independently. Median closest-grid /
clipped / deposited-angle RMSD in Å: initial nine 0.809/0.809/0.523,
packing four 0.328/0.398/0.385, replication four 0.441/0.608/0.608.
On all four replication sites a start could reach both deposited torsions
without exceeding ±15°, yet at each site a grid point was closer than
the exact-angle replay. Conversely, 1RBP required about 85° of χ1 change;
the unrestricted replay reduced 3.073 Å to 0.933 Å. 1GCS TRP68 still
had 1.744 Å error at matched angles. Pin:
`7f2127b7dfce7706f5d1ff8b9e1d4253006abd35efdee2873e333762c7c19c26`.

**Ring-only residual diagnostic.** For the start with smaller unrestricted
all-generated-atom RMSD (primary on tie), partition matched-angle residual
on the nine indole atoms, excluding CB. Decompose squared RMSD into squared
centroid displacement, the improvement on optimal proper rotation after
centering, and the remaining squared shape error. Reference fitting is
descriptive only. Report mean squared contributions per panel, not shares
of a median or RMSDs added as if they were squared errors.

Mean squared contributions, in Å²:

| Panel | Centroid displacement | Orientation | Internal shape |
|---|---:|---:|---:|
| Initial nine | 0.5837 | 0.1028 | 0.0026 |
| Packing four | 0.1381 | 0.0223 | 0.0033 |
| Replication four | 0.3909 | 0.0821 | 0.0024 |

After matching χ1/χ2, centroid displacement accounts for 82–85% of the
ring mean squared error in these panels. At 1GCS TRP68 the centroid was
1.743 Å from its deposited position, while the ring after rigid fitting had
only 0.052 Å shape RMSD. This localizes the residual to placement rather
than indole distortion, without identifying which anchor or bond angle
caused the displacement. All previous per-start RMSDs reproduced exactly.
Ring diagnostic pin: `1e8d456e3bfd62ba040213c9d67604adbd3b3d0b55e69b23372634d6aab7d7e9`.

**Attachment-frame localization (reference-assisted only).** Use the same
matched-angle start and nine ring atoms as the ring partition. Compare
original ring RMSD with two independent rigid transfers: express the ring
in the model N–CA–CB frame and transport into the corresponding deposited
frame at CB, or use CA–CB–CG frames at CG instead. Origin is the last
atom, x follows the last bond and z is the plane normal from the ordered
bonds. No least-squares fitting. Compare per-panel median RMSD and paired
improvements/worsenings; neither transfer is guaranteed to improve. The
deposited CB and CG were withheld, so neither transfer is a predictor.

Ring RMSD medians (original / CB frame / CG frame) were
0.551/0.511/0.139 Å, 0.406/0.319/0.136 Å and 0.640/0.561/0.166 Å.
Moving into the CB frame improved ten sites and worsened seven. Moving from
the CB to CG frame improved sixteen and worsened one (packing 1GCS TRP42,
0.208 → 0.220 Å). 1GCS TRP68: 1.834 → 0.819 → 0.192 Å. Prior raw
diagnostics reproduced exactly. Evidence `indole-attachment-01` pin
`5131ab80edea1d0f99fc448ca0af345eb21b3e1c734d170a5078311f9785dfe3`.

**Isolate bond length from valence angle.** Starting at the deposited CB
frame above, first test translating the rigid ring along CB→CG only by the
deposited-minus-model bond length. Independently test rotating the ring about
CB to align CB→CG directions without changing length. Because χ1 is already
matched, this rotation changes the CA–CB–CG bend. Combining both corrections
must reproduce the CG-frame transfer pointwise. Keep all sites, compare both
single corrections with the same CB frame. No estimating an ideal angle from
the study or scoring the transfers as eligible generated structures.

| Panel | CB frame | Length only | Bend only | Both (= CG frame) |
|---|---:|---:|---:|---:|
| Initial nine | 0.511 | 0.517 | 0.150 | 0.139 |
| Packing four | 0.319 | 0.320 | 0.138 | 0.136 |
| Replication four | 0.561 | 0.563 | 0.171 | 0.166 |

Entries are median ring RMSD in Å. Both corrections reproduced the CG-frame
transfer pointwise for all 34 starts. Bend alone improved on the CB frame
at 16/17 sites; length alone barely changed the panel medians. A separate
direct CA–CB–CG measurement on the zero-offset poses and the deposited
coordinates reproduced every bend magnitude. Both starts used 109.44° at
every site. Sixteen deposited angles were larger, with 1GCS TRP68 at
122.83°; 1LZ1 TRP34 was smaller, at 100.66°. Do not fit a replacement angle
to these sites. Independent candidate for a subsequent masked test:
OpenMM's `amber14/protein.ff14SB.xml` (SHA-256
`d9f9779c09d67cd5f8bc657692f174ffab14c469dfd06d560ac1899fa7e976b8`)
assigns TRP CA/CB/CG types CX/CT/C* and an equilibrium angle of 115.6°.
That is an energy parameter, not a measured site angle or a qualified
replacement for the geometry authority. Bond and direct-angle evidence:
`c99bdd46527357866cd666fc81a7c2079ec64e65045ee90fda542247ef274038`,
`bca4b61396229fda34780f56f15813ca47fae2bc8f5d225f05945ac0bd1eb389`.

**Masked single-angle control (retrospective).** Use all five sealed slots
in indole-joint-02. Keep original coarse primary, generated CB, original
χ1/χ2, intrinsic ring and bond lengths. Construct one candidate at the
independently specified ff14SB bend of 115.6°. Reproduce the original seed
first; retain unchanged raw/rounded geometry gates. Score original and only
accepted candidates after eligibility lock. No alternate angle, minimization,
re-ranking or reference-assisted frame. This tests the parameter on known
sites, not prospective generalization.

All four admitted candidates passed unchanged geometry gates; 1IGD remained
excluded. Independent raw-coordinate readback verified unchanged CB and χ1/χ2,
115.6° CA–CB–CG, exact identities and rounded fixed-frame RMSDs. Original →
angle control (Å): 1LZ1 TRP34 0.894 → 1.080; 1LZA TRP62 1.091 → 0.917;
1SHG TRP42 0.817 → 0.790; 2LZM TRP138 0.629 → 0.376. Median 0.856 →
0.854 Å. Three gains but one real loss, with essentially unchanged median.
Preserve the parameter as a research candidate only; the masked results
do not reproduce the reference-assisted improvements. `indole-bend-control-01`
pin `0c0c0cefa0e32c7a5a4d0ef29875643748f16bc58195619e1db719517e911a4d`.

**Final masked bend comparison — protocol before inventory.** Enroll the
third interior TRP in the original first chain of each of the five pinned
indole-joint-02 sources (1IGD, 1LZ1, 1LZA, 1SHG, 2LZM), following the same
occurrence and compatibility rules. Freeze literal site IDs and exclusions
before generation; no substitutes. Regenerate the same six-angle coarse
pool and freeze its original winner; generate exactly one 115.6° TRP pose
from that winner with the same CB, χ1/χ2, bond lengths and branch. Use the
unchanged raw/rounded eligibility checks. Lock every decision before RMSD
readback. Report every screened slot, paired exact-name RMSD, unpaired
refusals and paired medians separately from the four earlier sites.
These are repeat structures, not an independent-structure qualification.
Close this comparison regardless of outcome, with no refitting, fallbacks
or production/default change.

**Final result — close the fixed-angle comparison without adopting 115.6°.**
The two admitted third-occurrence sites gave one small gain and one larger
loss. Both proposals passed raw and rounded geometry checks.

| Structure / site | Original RMSD (Å) | 115.6° RMSD (Å) | Outcome |
|---|---:|---:|---|
| 1IGD | — | — | No third interior TRP |
| 1LZ1 TRP64 | 3.2243 | 3.3306 | Worsened |
| 1LZA TRP63 | — | — | Fixed geometry conflicts with an authority angle; excluded before generation |
| 1SHG | — | — | No third interior TRP |
| 2LZM TRP158 | 0.7654 | 0.7620 | Improved |

Paired medians: **1.995 → 2.046 Å** (two sites). The earlier four-site
retrospective control was **0.856 → 0.854 Å**. Independent constructor-free
readback reproduced the original rankings and both arms' exact-name RMSDs;
it checked CB identity/position, unchanged χ1/χ2, CB–CG length and all
intraring distances, and the prescribed bend angle. Full manifest:
`indole-bend-transfer-03/complete.json`,
`6c99725758f36477d06b7be022456c44f3d77f70975244ba8c43b7b7058191b1`.

The aromatic-pose studies support generating and diagnosing physically
distinct alternatives, not replacing the frozen primary selector. Deposited
angles localize placement errors but do not supply a masked predictor.
Retain the existing geometry authority, primary selection and research-only
alternative policy. No further angle tuning on these cohorts.
