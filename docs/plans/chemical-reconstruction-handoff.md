# Chemical reconstruction — active development handoff

**2026-12-22 [Split ARG restraints](../research/arg-split-restraints-2026-12-22.md).**
Distal-only softening fell to 10/34 full; proximal-only reached 15 vs
12 control but had large regressions when the index switched. Post hoc
repeat of just the original winning start with softer χ1–2 kept 15/34,
no full loss, worst RMSD regression 0.102 Å. Separate repeated setup
cost 35.5–37% extra. Preserve this as a candidate for independent tests,
not a qualified change. Local backbone-dependent starts gave 14 heavy
hits with 35 initial crystal failures. Keep licensed material private,
ten-start research control, public behavior and the closed 24 unchanged.

**2026-12-22 [ARG torsion scores and restraints](../research/arg-torsion-priors-2026-12-22.md).**
Keep ten-start control. Local research-only fa_dun addition lost 1TIG;
periodic rescoring and stronger refinement gave no gains. Soft quadratic
refinement plus fresh H readback gave 14 vs 12 full, but lost 2CKX,
worsened median symmetric RMSD 1.217→1.471 Å and fell 5→4 on the six.
1B8E and 2I1B are threshold-sensitive. No qualification, licensed data
publication, public change or opening of the 24.

**2026-12-22 [ARG score limits](../research/arg-score-limits-2026-12-22.md).**
At ten fixed starts, 12/34 is the maximum full count for any nonnegative
reweighting of the three original terms with stable ties. In 1A32, 1IHB
and 1GVP an earlier start dominates the only full pose. Restoring the total
donor bonus changed no winners. A scalar crystal increment cannot recover
1GVP without worsening 1A19. Historical score replay only; no new H runs,
public changes or access to the reserved 24.

**2026-12-22 [ARG distal search](../research/arg-distal-search-2026-12-22.md).**
Keep ten steric starts. Distinct χ1–3 dropped full hits 12→9/34;
bounded diversity and paired χ3/χ4 alternatives stayed at 12. All
passing starts now have downstream evidence (53 new preparations).
Wider distal bounds ±40° recovered heavy coverage only at 1BFG, with
no gain in selection. No H qualification of the wider range. Keep
the public backend unchanged and the 24 deposits closed.

**2026-12-22 [ARG angles and crystal contacts](../research/arg-contact-geometry-2026-12-22.md).**
At ten starts, adding crystal protein acceptors recovered 1GVP (12→13 full)
but worsened 1A19 by 2.317 Å. The same 1GVP gain repeated at five and
fifteen; count it once. Acceptor angles left winners unchanged. Donor
weighting lost three hits, reproduced by attenuation alone. Ten-start
coverage through χ1–2/3/4 was 32/24/19 of 34 at 40°; distinguish these
from RMSD hits. Keep the existing research control, public behavior and
sealed 24. No repeat H preparation or qualification.

**2026-12-22 [ARG selection losses](../research/arg-selection-losses-2026-12-22.md).**
At ten starts 17/34 masks lack a close passing candidate, two lack a
quality pass among close poses, three lose an available full hit in ranking
and 12 succeed. Both medoids fell to 3/34. Removing any one score term
lost hits. Extending to 40 clear starts raised heavy coverage to 23 but
selected only 12 close poses, including a regression at 1TIG. Retain the
ten-start research control. No repeat H preparation, new deposits or
public changes. Keep the 24 reserved deposits sealed.

**2026-12-22 [Memory and shared ARG rotations](../research/rss-2026-12-22.md).**
Isolating the search imports saved 31 MiB peak in both passes (17.1%
and 16.7%). The generated leaf package is private measurement scaffolding.
Preserve the checks and avoid importing unrelated ranking/reporting tools
when integrating later. Shared χ prefixes saved ~41% on the initial grid
and ~5% overall. Clearing cached authority after each search did not
consistently reduce peak RSS. Same 34 masks and winners; no qualification,
public changes or access to the reserved 24.

**2026-12-22 [Ten-start cost study](../research/ten-cost-2026-12-22.md).**
Combined per-search PDB template, lazy crystal checks and local solver
scratch saved 39.5% / 34.8% total versus historical ten-start search
with complete trace agreement. Preserve ≥15 clear admission even when
refining ten and validate all three XYZ fields. PDBFixer still had lower
median latency and peak RSS; five slow cases drove its higher total.
Accuracy unchanged (12/34). No production integration or new deposits.

**2026-12-22 [Adaptive search and water donor diagnostic](../research/adaptive-2026-12-22.md).**
Expanding 19/34 masks gave 12 full hits at 360 starts. A post-hoc
uniform ten-start control also reached 12 at 340. The adaptive gain
matched the panel-stratified random expectation. Retain the five-start
control. The specific 1BM8 donor diagnostic removed both ARG clashes
while retaining a strong ASP14 contact, still below the blanket cutoff.
Keep that original violation visible; no general exception, default
change or qualification. All 24 reserved structures remain sealed.

**2026-12-22 [ARG shortlist and water trials](../research/shortlist-2026-12-22.md).**
366 distinct prepared poses. Primary rescue and frequency prior stayed at
10/34 full hits. Diversity reached 11 with one quality regression. Fifteen
starts reached 13/34 (17 attainable) with all three gains in development
and three individual RMSD regressions. Median warm times five/fifteen/
PDBFixer were 204/392/129 ms on six masks. Keep five as the cost control.
Strict water correction recovered 1REX; retain the 1BM8 refusal because
the current steric rule conflicts with the ASP14 donor angle. Investigate
contact classification independently before changing any thresholds.
No public changes or access to the sealed 24.

**2026-12-22 [Final contact ranking and complete shortlist audit](../research/contact-ranking-2026-12-22.md).**
Among 145 admissible screened CCD81 proposals, 13 of 34 masks had a
full analytical hit after automatic preparation. Re-evaluating radial
on the refined pose gave 9 hits vs 7 initial; adding the directional
bonus gave 10. Only the flagged 1HEL benefited from that bonus over
refined radial. Keep the two separate. The fast path reproduced the
choices with a 4 ms median rescoring step. CPU controls found water H
clashes on 1BM8 and 1REX. On CPU the new selection gained 5 → 8 full
hits; generated-only NH1-cis raised exact hits 0 → 8 while preserving
symmetric evaluation. No public changes.
Prioritize H-context stability and improving coverage beyond the five;
avoid tuning against retrospective best indices. Keep the 24 sealed.

**2026-12-22 [CCD81 ranking, naming and cost](../research/ccd-ranking-2026-12-22.md).**
Of 34 reused ARG masks, 23 had admissible close heavy poses after exhaustive
refinement. Initial image screening plus radial ranking recovered both
refusals and gave 31 quality / 7 full hits vs 28 / 6 for sterics; lost 1LKI,
zero development hits. Screening with final-only radial retained more
close starts and tied the hit count. Keep the 24 deposits closed. Investigate
final selection and the ideal CCD NH2-cis convention before wider use.
No relabeling or public changes. The single native 2GBP case is heavy-only.
In-memory steric search matched 170 attempts and improved paired warm
runtime vs the previous local implementation; no general speed win over
PDBFixer and peak memory remains higher.

**2026-12-22 [Local ARG reconstruction without system parameterization](../research/arg-light-2026-12-22.md).**
From masked bytes, CCD placement, 81 χ combinations and five local
refinements produced 32/34 winners. Analytical H gave 6 full hits,
optimized H 4; inherited radial starts with local fitting gave 9 and the
radial five control 10. Keep both image failures. Synthetic transplants
and explicit parameterization guards passed, native mixed-complex accuracy
remains open. Cold computation median 615 ms versus 206 ms seeded PDBFixer;
bound the path-keyed audit cache in batch trials. No public change or new
24-deposit evaluation. Prioritize ranking and repeated parsing costs.

**2026-12-22 [Joint ARG refinement and all-start audit](../research/arg-joint-2026-12-22.md).**
On reused 18/10/6 masks, joint five with optimized H improved quality
28→32/34 but stayed at 10 full hits (gained 1DSL, lost 1REX). Keep
radial five as control. Separate ff14SB relaxation with a moving N–H
plane restraint gained 1RHB but failed heavy geometry on 1A32, 2DYI and
1KEX. Neither route is qualified. Isolate H freedom on reused masks;
the next 24 deposit IDs and comparison are frozen, still unevaluated.

**2026-12-22 [ARG exposure and initial-pose retention](../research/arg-exposure-2026-12-22.md).**
Centering the radial score reversed its sparse-contact preference and
reduced historical transfer hits from 4/10 to 2/10 after five starts.
On 20 new deposits, eight masks were declared; 1QMR failed shared-heavy
and 2H2C failed SCALE verification. Radial and centered five each had one
full hit (2CKX) among eight declared masks, six evaluable. Centered five
lost 1GVP to image failures. Retaining low-overlap starts lost two older
hits and gained none on the new panel. Do not promote either change.
Track 2DYI internal H clashes, the 1BGF HE plane failure and 1DSL contacts;
keep rejected parents and pre-grid failures in the denominator ledger.

**2026-12-22 [Five-start selection and H regressions](../research/arg-selection-2026-12-22.md).**
On reused transfer masks five starts gave 9/10 expanded quality passes
and 4/10 symmetric hits after analytical H. The gain was related 1REX;
unflagged hits stayed 1/5 and median error worsened. Guarded 1RHB had
internal H clashes; five starts retained one Probe pair. 1WBA's sole
hit ranked 169/229 and full refinement moved it outside 1 Å. Keep the
reference-selected diagnostic out of predictive results. Test exposure
bias and preservation of acceptable initial poses on family-separated
inputs before considering any public change.

**2026-12-22 [Local ARG refinement and H trials](../research/arg-local-2026-12-22.md).**
On 18 retrospective masks continuous χ refinement from corrected radial
followed by analytical H gave four symmetry hits passing broad, target
H and expanded Probe checks. Two crystal rejections remained. Shortening
those steps retrospectively yielded a fifth hit. Keep the 1BVL HB3
finding: include HB2/HB3 whenever analytical H placement rewrites them.
Check both equivalent and exact terminal N labels. The 0.05 Å ordered
five-atom hard plane is unsuitable for partial observations: five of 25
partial masks had unavoidable violations. Soft CD projection and methyl
rotations remain private. All 18 radial CPU pairs were byte-identical
on this host; do not force a production platform. The CCD ideal NE–CZ
length exceeds the range in the 204 observed ARG side chains examined.
On the frozen transfer panel 10/19 parents qualified. Guarded refinement
gave 10/10 initial broad passes, then 9/10 broad and 3/10 quality hits
with analytical H. Only 1/5 sequence-unflagged cases met the endpoint.
Legacy published 10/10 with no mutual broad passes. Keep these rules
private. Investigate the 1WBA ranking miss and the 1RHB H regression
before a larger family-separated comparison.

**2026-12-21 [Conjugated-group trials](../research/conjugated-trials-2026-12-21.md).**
The local heavy plane CZ/NE/NH1/NH2 leaves ARG CD unconstrained during
regularization. A private five-atom plane in the builder kept all 18
CD offsets below 0.002 Å, still 11 broad passes. Test partial masks
with observed terminal atoms separately. Correcting the grid before
selection raised availability to 13/18 but retained three chosen hits;
none passed site H and local Probe together. HG2/HG3 contacts with the
terminal group account for much of the analytical H regression. Test local
torsion adjustment with explicit internal contacts. GLN/ASN terminal NH2
placement repeated on 34 saved sites with remaining clashes. Of 12 new
deposits two qualified, one sequence-related to development. Keep the
private research scripts separate from public prepare.

**2026-12-21 [ARG ranking and H pilots](../research/arg-pilot-2026-12-21.md).**
Radial contacts gave 3/18 hits and soft sterics 2/18 after broad checks.
Across 64 distinct preparations no ≤1 Å hit passed both the additional
H geometry screen and nuclear Probe locally. Analytical H improved site
geometry but increased severe pairs. Five starts had out-of-plane ARG CD;
test the complete CD/NE/CZ/NH1/NH2 frame before ranking. Joint H search
recovered two double masks (7/8 broad). Automatic OpenCL varied on A114;
CPU and Reference each repeated, all nine failed the extra H screen.
Research only; retain all earlier failures and production/license gates.

**2026-12-21 [joint selection and H repeats](../research/joint-and-h-2026-12-21.md).**
On 38 mutual strict transfer passes the selector's mean RMSD gain over shared
was just 0.013 Å (11 wins, nine ties, 18 losses); it gained six admissions.
Legacy `.dat` parent names require exact variant-aware interpretation. Joint
selection and independent crystal each passed 5/8 double masks. Fixed seeds
reduced H variation but failed to eliminate it. ARG had ≤1 Å candidates
after image checks on 12/18 sites and zero top-ranked hits. Private only.

**2026-12-21 [transfer and independent review](../research/reconstruction-followup-2026-12-21.md).**
Strict replay retained 44/49 masks from 10/33 admitted deposits, nine hits
within 1 Å. On those 44, median 1.922 Å vs legacy 2.800 and shared 2.289,
but only 16 wins vs shared, nine ties. Keep the veto on generated symmetry
mates across fallback choices, full staged-input replay and H checks.
Earlier 40/40 survived; older 34/36 dropped to 29/36. ARG prior and double
masks remain mixed, GLH35 isolated repair only. No public promotion.

**2026-12-21 [grid ranking follow-up](../research/grid-ranking-2026-12-21.md).**
On 40 after-CB masks from eight new X-ray parents, crystal-image filtering
plus neighborhood support and reference-free fallback passed 40/40 local
checks, 10 within 1 Å, median 1.551 Å vs shared 2.404 and legacy 2.661.
Probe found 53 local severe pairs vs 103 and 157. Only five mutual legacy
passes; no sub-Å ARG hits. Keep GLH admission limitations, the 1SRL NMR
exclusion, individual regressions and full uncertainty visible. Private only.

**2026-12-21, private [paired experiments](../research/reconstruction-paired-2026-12-21.md).**
Three of twelve deposits qualified. On 13 new after-CB masks shared-heavy
passed 13 local audits vs legacy 2, yet was closer on just 5. Expanded
heavy-only search reached ≤1 Å on 12/13; packing selected 0/13. On earlier
panels, Probe found fewer local severe pairs in aggregate, no global gain.
Geometry-only replay recovered three known local failures, with large residual
ARG61 error. Full-pool head clustering worsened the selected ARG19 RMSD.
No selector promotion or replacement qualification.

**1SRL ARG19 equal-budget diversity check (0.10.2, private).** Both lists
had nine slots including the unrotated pose. The alternative kept the vacuum
minimum and scanned in vacuum-energy order, accepting candidates separated from
every retained pose by ≥30° on at least one periodic grid axis. Five poses
overlapped; all 13 unique candidates passed readback. With identical OBC2
background, the selected RMSD changed from 2.215 to 2.184 Å. Neither shortlist
retained either audited sub-Å candidate. Retrospectively those two were vacuum
energy ranks 254 and 397 of 1995; the diverse list filled at rank 26. This
single-site result does not test OBC2's ability to select the two discarded
candidates. Evidence: `docs/research/arg-diverse-a19-2026-12-15.csv`.

**Observed ARG prior and fine-grid transfer (0.10.2, private).** The frozen
six-angle Gaussian kernel (30° φ/ψ, 20° χ1–χ4, circular differences) used
283 complete, unit-occupancy ARG observations from 27 crystal structures.
Donor filtering excluded test IDs, shared CATH homologous superfamilies,
missing classification, and chain sequence matches (≥30% identity over ≥70%
of the shorter sequence). One donor, 1MDH, had no PDBe CATH response (404).
The prior picked no closer first choice than ordinary OBC2 on five matched
lists: three regressions and two identical choices. First near-native ranks
(prior vs OBC2) were 8 vs 9 on 1STN A35 and 7 vs 5 on 3SSI A29; neither
method had a top-three hit. These are selected research cases, not a population
estimate. On the ±10° transfer grids, only 1SRL A19 gained sub-Å candidates:
two passed readback, both lost at vacuum-energy shortlisting. 1PHT A9 and
2LYZ A5 still lacked sub-Å candidates. Keep production unchanged.
See `docs/research/arg-observed-{scored,coverage}-2026-12-15.csv` and
`scripts/probe_arg_observed_prior.py`; donor identities and PDB digests are
retained locally in `tmp/arg-observed-01/donors.json`.

**ARG ranking and coverage checkpoint (0.10.2, private).** Frozen comparison:
ordinary OBC2 score; tighter relaxation of the same generated H; tighter
relaxation including generated H on surrounding protein/water heavy atoms
within 4.5 Å of a guanidinium N/C in *any* admitted candidate. The mobile
environment and initial surrounding H are the same across each ranked pool.
All heavy atoms and observed H stay fixed. For the tight modes the OpenMM
tolerance is `5*sqrt(mobile_fraction)` with at most 500 iterations; final
mobile force RMS is recorded, not assumed converged. These are diagnostic
scoring arrangements: selected structures are the original saved candidates.

- **1STN ARG35:** all three choices are pose 726, RMSD **1.813 Å**.
  Tightening the original minimization reduces its mobile force RMS from
  72.1 to 2.1 kJ/mol/nm, without rescuing the rank. Across 30 passing poses,
  shell relaxation adds 47 generated H. The highest-ranked sub-1 Å pose
  moves from rank 9 (pose 634, +74.5 kJ/mol vs winner) to rank 5 (635,
  +27.3 kJ/mol). In the original protocol 634 minus 726 costs +26.8 kJ/mol
  for direct guanidinium–water interactions, +3.9 for guanidinium–nonwater
  environment (+40.4 LJ, −36.5 Coulomb), +20.0 for whole-system implicit
  solvation. Net bonded terms +3.3 and intra-ARG direct nonbonded −0.7 do
  not explain the gap by themselves. These are differences between scoring
  states, not measured binding energies; partial terms are not additive to
  the total without the remaining nonbonded interactions.
- **3SSI ARG29:** perturb every one of the 116 admitted coarse angle tuples
  by ±10° on one axis, also retaining each original. Of 1,044 unique tuples
  953 passed the grid screen. Two (0.937 and 0.963 Å) independently passed
  all saved-output checks; both reached the eight-pose vacuum-energy shortlist.
  All three solvent protocols still chose 1.965 Å (full pass). Shell ranked
  the near-native alternatives fourth and sixth. This improves the *set* over
  the prior best 1.027 Å. Do not attribute the selected improvement vs coarse
  OBC2 (2.618 Å) solely to finer sampling: the shortlist changed too.
- **Transfer:** first eligible ARG on the previously qualified 1PHT, 1SRL and
  2LYZ panels (A9/A19/A5); no replacement. Top eight vacuum energies plus the
  initial pose if eligible, for matched shortlists of 9/9/8. All three solvent
  protocols chose the same passing poses, at 1.827/2.477/2.078 Å. The full
  coarse pools (22/236/48 eligible) contained zero poses ≤1 Å: no evidence
  of increased near-native selection. Keep the public selector unchanged.

[Per-candidate ranking, forces and energy terms](../research/arg-shell-scoring-2026-12-10.csv),
[selected PDB readbacks](../research/arg-shell-selected-2026-12-10.csv),
[grid coverage](../research/arg-shell-coverage-2026-12-10.csv). Private artifacts:
`tmp/arg35-rule-{original,tight,shell}`, `tmp/arg-rule-{arg29,transfer}-01`
and sibling scoring directories. The two retrospective close-pose readbacks
are in `tmp/arg-rule-arg29-01/near-readback.csv`.

**Private solvent-screened pose ranking (0.10.2).** `scripts/probe_solvated_pose_rank.py`
admits saved outputs without parent coordinates, then ranks using ff19SB +
OBC2 implicit solvent (1.6 nm nonperiodic cutoff; retained crystal waters).
Every score for a mask uses one common surrounding H arrangement. Only generated
H bound to masked heavy atoms or their directly bonded boundary atoms (CB)
can relax (up to 100 minimizer iterations);
heavy coordinates stay fixed. These are bounded scoring energies, not binding
free energies or proof of convergence. The winner's original PDB and `.dat`
are copied unchanged and independently reread. No public selector change.

On the frozen pre-grid sets, MET6 improves from 1.101 to **0.634 Å** (11
eligible); ARG35 from 2.907 to **1.813 Å** (30 eligible; one original geometry
failure excluded). Among ARG35's 30 options the best-ranked sub-1 Å pose is
only ninth. Switching background H from the first to the last eligible file
retains both winners. An earlier diagnostic omitted the generated CB hydrogens
from the mobile set, spuriously holding the CB–H orientation fixed when CG
rotates. Its ARG winner changed with background (2.202/1.813 Å). Those initial
scores are superseded; retain the boundary-H regression.

On two separate retrospective **binary-choice** panels (ordinary shared vs
previous vacuum post-H choice), all 26 outputs pass, nine within 1 Å. Relative
to keeping the original whenever it passes and otherwise taking the passing
alternative: ten lower RMSDs, 16 ties, zero losses, one extra 1 Å hit (1LZ1
A5 2.710→0.267 Å). Four of the ties had only one admissible choice. Do not
equate these two-choice counts with searches over full independent grids.

On the retained 3SSI masked sources, re-enumerating the post-H grid reproduced
both historical vacuum winners byte-for-byte before OBC2 scoring. GLN87
improved 2.585→0.201 Å (37 admitted poses, three within 1 Å); ARG29 regressed
1.602→2.618 Å (116 admitted poses, zero within 1 Å, best available 1.027 Å).
Both chosen outputs passed independent readback. The reference-free score
helps two specific full-grid cases reach 1 Å but is not qualified to replace
the public selector. For arginine, distinguish ranking failure (ARG35 has
five passing sub-1 Å alternatives) from inadequate candidate coverage (ARG29).
[Candidate scores and retrospective RMSDs](../research/solvated-rank-candidates-2026-12-10.csv);
[selected structures and readbacks](../research/solvated-rank-selected-2026-12-10.csv).

**All eligible poses through saved H placement (private, 0.10.2).** Before
looking at reference RMSD, `scripts/probe_pregrid_all_poses.py` freezes every
eligible rounded heavy pose from the retained grid, then runs each independently
through shared prepare. The private worker rebuilds the exact angle assignment,
compares it to the frozen points, and reapplies raw/rounded geometry and ownership
checks. A 0.001 Å change to the requested MET CE coordinate refused publication.
Final readback confirms all frozen heavy coordinates for every published pose.

| Mask | Published | Full passes on first H placement | Full passes within 1 Å | Best passing symmetry RMSD |
|---|---:|---:|---:|---:|
| 2LZM MET6 | 11/11 | 11/11 | 2 | 0.550 Å |
| 1STN ARG35 | 31/31 | 30/31 | 5 | 0.594 Å |

All seven near-native heavy poses passed with H present. All 42 outputs preserved
observations and exact `.dat` ownership and built with the force field. Thus for
both masks the minimal-rotation ranking, not loss of the close poses during H
placement, explains the selected misses. These are attainable *retrospective*
scores, not a reference-free selection result. The sole first-run failure,
1STN pose 647 (1.603 Å), had CG–HH21 at 1.857 Å (limit 2.0 Å). Two additional
exploratory H placements on that same heavy pose failed once (CG–HH22, 1.912 Å)
and passed once. These repeats are not separate poses or first-run successes.
[Per-pose results and repeat labels](../research/pregrid-all-poses-2026-12-10.csv).

**Transfer panels for pre-grid refusal.** On panel 1, 1PHT and 1SRL qualified
(two SH3 domains, eight masks each). 7RSA parent preparation would alter an
explicit bond; 1RHD lacked the CSS CCD. On the separately declared follow-up,
2LYZ qualified (20 masks); 1L63 required BME/Cl CCDs, and 1RN3 needed altloc
selection. Preserve these four parent refusals. All 36 admitted masks already
published in ordinary shared mode (30 full passes, three within 1 Å); legacy
had five full passes and none within 1 Å. No pose was retried on these new
parents: the six published geometry failures are downstream of this intervention.
See the [paired transfer rows](../research/pregrid-pose-transfer-2026-12-10.csv)
and [parent readbacks and source hashes](../research/pregrid-pose-transfer-parents-2026-12-10.json).
The separately declared within-parent control then ran 20 sites each on 2LZM
and 1STN. Ten input hashes repeated prior masks, including the two known
pre-grid failures. Both again passed private readback at 1.101/2.907 Å;
among the other 30 masks (new sites, same structures), all shared runs
published and 26 passed, seven within 1 Å. No new site triggered this grid.
The four post-publication failures are not pre-grid repair failures. Across
the 36 new-structure masks and 30 new sites on prior parents, there is still
no independent qualifying failure on which to estimate transfer.

**Private pre-grid rescue: full shared prepare on the two known refusals.**
`python -m scripts.probe_pregrid_rescue MASKED_INPUT.pdb NEW_OUTPUT.pdb`
uses the ordinary shared prepare pipeline with a research-only heavy worker.
The ordinary builder must first refuse the joint fit. For a canonical long
after-CB mask, both raw and rounded baseline audits must report *only*
`generated-context-minimum-separation`. The expanded torsion grid may then use
that start. Every trial must pass the full local heavy audit and the
request-bound addition measurements before **and** after PDB rounding.
Rank by smallest sum of squared angular offsets, using frozen grid order
for ties. No reference coordinates participate in construction or ranking.

| Mask | Eligible heavy poses | Selected offsets (degrees) | Full prepare/readback | Selected symmetry RMSD | Best eligible heavy pose, retrospective |
|---|---:|---|---:|---:|---:|
| 2LZM MET A6 | 11/189 | −90, 0, 0 | 3/3 | 1.101 Å | 0.550 Å (2/11 within 1 Å) |
| 1STN ARG A35 | 31/729 | 30, −120, 0, −120 | 3/3 | 2.907 Å | 0.594 Å (5/31 within 1 Å) |

These are repeated H placements on **two masks**, with the same heavy pose
per mask. All six saved PDBs preserved observations, correct heavy composition
and `.dat` ownership, passed local geometry and stereo, and built 2,998/2,475
particles respectively. Ordinary shared prepare refused both before publication;
legacy published both but failed local geometry. There are no mutual passing
legacy pairs for accuracy comparison. The retrospective best heavy poses have
not been qualified through H placement. No change to public selection or CLI.
[Paired readbacks](../research/pregrid-rescue-2026-12-10.csv);
private trial coordinates, logs and per-angle findings: `tmp/pregrid-rescue-01`.

**Geometry-only rescue: independent transfer and pre-publication diagnosis.**
Frozen rule: first ≤20 eligible internal after-CB masks per deposited parent,
file order, repeat families allowed (`probe_long_rotamer_transfer --prepare-only
--sites-per-parent 20`). Of six declared parents, only 3SSI passed preflight
(1,616 particles). 1BRS required altloc selection; 1FKB preprocessing would
affect an explicit bond; 1IG5 lacked an Mg CCD; previously studied 1UBQ had
partial occupancy; 2PTL was multi-model. None was substituted or counted as a
failed mask. All 15 eligible 3SSI masks ran on all arms. Legacy/shared/rescue
published 15/15 each; full passes 0/13/15, and full passes ≤1 Å 0/1/1.
All 13 prior passes preserved PDB and `.dat` bytes. Both published isolated
geometry failures were rescued, with unchanged `.dat`: ARG29 1.602 Å and
GLN87 2.585 Å symmetry-aware RMSD. This is transfer of geometry repair on
one new structure, not increased near-native pose accuracy. [Per-mask results](../research/geometry-rescue-transfer-2026-12-10.csv).

Separate replays from the retained masked snapshots reproduced the exact
pre-publication refusals on 2LZM MET6 and 1STN ARG35. In both, raw and rounded
initial proposals failed only `generated-context-minimum-separation`; **zero**
torsion candidates were enumerated. The final joint fit failed a severe clash
(MET6) or angle and clash (ARG35). A diagnostic expanded grid applied to the
same rounded starting coordinates had 11/189 and 31/729 poses passing local
heavy geometry respectively. No hidden target coordinates or complete parent
are used by `scripts/probe_refused_long_sidechains.py`. These are not published
repairs or evidence for a particular rotamer rank. Next experiment: use that
specific initial separation failure as a private torsion-search starting point,
retaining full candidate validation, observed coordinates and ownership.
[Source hashes, parent decisions and replay evidence](../research/geometry-rescue-transfer-evidence-2026-12-10.json).

**Geometry-only rescue (0.10.2, private).** `python -m scripts.probe_h_ranked_rotamers
PANEL OUT --geometry-only` checks the saved shared structure before enumeration.
It preserves a passing PDB and `.dat` verbatim. Only a single after-CB mask with
an isolated local geometry failure admits a search. The target state, chemical
bonds, global chirality, force-field assembly, exact ownership and observations
must pass independently, including on candidate readback. The reference is
opened only for evaluation. Controls with corrupt variant metadata, an omitted
`.dat` addition or an altered observation refused *before* enumeration.

| Cohort | Masks | Full passes: legacy / shared / rescue | Full passes ≤1 Å: legacy / shared / rescue |
|---|---:|---:|---:|
| Frozen 1ENH/2RN2/1LZ1 | 14 | 2 / 11 / 14 | 0 / 4 / 5 |
| Frozen 1R69/1TIM negative control | 9 | 2 / 8 / 8 | 0 / 2 / 2 |
| New 2LZM/1RIS/1SHG | 15 | 1 / 14 / 14 | 0 / 3 / 3 |
| New follow-up 1STN/1PGA (2HPR parent refused) | 8 | 1 / 7 / 7 | 0 / 1 / 1 |

Frozen rescues: 1ENH A12 0.348 Å, 2RN2 A27 1.553 Å and 1LZ1 A13
1.551 Å. 1TIM A14 still had no admissible alternative. Five new parents
qualified before masking; 2HPR required undeclared CSO/SO4 chemistry. No new
mask had an isolated *post-publication* geometry failure: 21 passed unchanged,
and 2LZM MET6 and 1STN ARG35 had no shared output to rescue. This establishes
preservation on new sites, **not** transfer of the rescue or improved pose
accuracy. Next test an independently declared cohort of published local failures.
Use `scripts.probe_long_rotamer_transfer --prepare-only` for parent/mask
preparation without the unrelated heavy-only oracle trial. See
[paired readbacks and byte comparisons](../research/geometry-only-rescue-2026-12-10.csv).

**Post-H fallback decision (0.10.2): keep private.** `probe_h_ranked_rotamers
--fallback` copies the shared PDB and `.dat` unchanged only if no trial survives
and reference-free readback confirms observations, canonical heavy edges, exact
composition/ownership, local geometry, L chirality and force-field assembly.
The comparator independently checks saved outputs against the complete parent
after selection. No cutoff or energy ranking changed.

On frozen 1R69 ARG5 the all-moving-atom filter flags HD3–A59 CA (1.895 Å,
cutoff 2.00) and HE–A59 O (1.707 Å, cutoff 1.82); neither endpoint is a
reconstructed heavy atom, so the baseline local audit does not count them.
Fallback restores baseline validity, not improved contact distances. 1TIM A14
still refuses: CE–B74 H (1.864 Å) fails even the baseline audit. Replay:
8/9 full passes, 5 within 1 Å, vs shared 8/9 and 2. The two mutual-pass losses
in accuracy are ranking errors: both initial poses passed the contact screen.
For 1TIM ARG4, rotations (0,0,90,120) lower Amber energy by 125 kJ/mol but
worsen symmetry-aware RMSD 2.636→3.472 Å; LYS5 (−90,0,0,120) lowers energy by
207 kJ/mol while RMSD worsens 2.855→5.204 Å. Fallback does not fire in either case.

On new RCSB deposits 1ENH, 2RN2 and 1LZ1 all three complete parents qualified;
no refusal, 14 first-eligible after-CB masks. [Per-mask results for both panels](../research/post-h-fallback-2026-12-10.csv).
Full passes legacy/shared/private: 2/11/14 of 14; full passes within 1 Å:
0/4/4. All private poses came from the grid (zero fallbacks), preserving
observations and `.dat` ownership. Private vs shared on 11 mutual passes:
4 better, 5 worse, 2 ties. Two new 1 Å hits replace two lost ones.
The predeclared accuracy improvement fails. Raw parent hashes, plans and
selection traces: `tmp/post-h-fallback-parents-01`, `tmp/post-h-fallback-fresh-01`
and `tmp/post-h-fallback-replay-01`. Further work should distinguish rescuing
failed geometry from reranking already-passing sidechains.

**Shared Zn/Ca repair and post-H pose selection (0.10.2).** With a pinned ion CCD,
the shared heavy backend now handles a single missing coordinating His nitrogen
or carboxylate/amide oxygen in the supported declared shells, and the missing
central carbon in a retained bidentate calcium carboxylate. Both complete parents
passed first. On 1CA2 and 2GBP the [five matched repairs](../research/shared-pinned-metals-2026-12-10.csv)
passed saved-coordinate, ownership, local geometry, shell and system readback
(0.027–0.089 Å). Explicit incompatible HIP refused at both Zn sites. No support
for rebuilding the ion or inferring unreported metal links is established.

The [private post-H selection trial](../research/post-h-rank-2026-12-10.csv)
rotates generated sidechain atoms and attached generated H together, screens
short contacts and ranks surviving poses by single-point Amber energy. It does
not regenerate or minimize H separately per candidate. On the first 12 masks,
shared → private full passes were 11 → 12 (2 → 3 within 1 Å); 1AKI MET12 now
passes at 0.274 Å. On nine new 1R69/1TIM masks, full passes fell 8 → 7 while
full passes within 1 Å rose 2 → 5. On seven mutual passes four improved, two
worsened and one tied in symmetry-aware RMSD. 1R69 A5 lost its publication;
1TIM A14 had no passing private candidate either. 1BPI was refused at parent
admission (alternate conformers), before masking. Keep ranking private.

**Latest shared H-contact checkpoint (0.10.2).** The [frozen replay and fresh
paired results](../research/legacy-replacement-readiness-2026-12-10.md#общий-prepare-контакты-новых-водородов-после-химической-достройки)
supersede the shared-mode pass count below. Frozen H: 139/149, with 17 generated
H moved and no loss; full new prepare: 138/149, eight gains and one lost pass
(2CI2 I62 after Cβ). Heavy pose RMSD is unchanged. The separate 12 masks pass
12/12, only 2/12 within 1 Å. Do not apply these rotations to retained ligands
or measured water H. The next pose milestone still needs better candidates and
selection on new sites. The checkout-focused suite passed 109 tests; the wheel
smoke prepared 2CI2 I21 O and built 1,268 particles on independent readback.
The fast run passed 4,620 tests (three optional Torch/Biotite skips, 34 slow
deselections); the final focused run includes the additional >30° ammonium
regression. See `tmp/shared-h-contacts-fast.log`.
Private ±30° single-axis offsets now bring a geometry-admissible pose within
1 Å for 22/25 old masks and 10/12 fresh 1AKI/1BTA/1PGB masks. On the fresh
panel 12–6 selects one such pose out of 12 on either grid. Keep this selector
private. A specific new regression is 1AKI MET12 CE against A28 HB2 (1.836 Å):
legacy passes, shared does not. See the [transfer measurements](../research/legacy-replacement-readiness-2026-12-10.md#длинные-цепи-расширение-набора-поз-на-новых-структурах).

**2026-12-10: shared prepare and pose coverage.** Continue on
`feature/chemical-reconstruction`, version 0.10.2. See the [replacement audit
and evidence](../research/legacy-replacement-readiness-2026-12-10.md#общий-prepare-и-повторная-проверка-standalone).
Shared heavy repair is opt-in. The main panel now separates the shared
route, standalone and legacy; repeated H trials are outside that denominator.
For long-sidechain pose work, distinguish candidate availability from ranking
error on fresh sites before changing the selector. Preserve the immutable-ring
refusals and the earlier comparison as independent evidence.

Verification at the first shared-heavy checkpoint: 4,615 fast tests passed,
three optional Torch/Biotite skips and 34 slow deselections. The installed
0.10.2 wheel ran `zbs --heavy-backend chemical-reconstruction --no-solvent`
with GROMACS naming (`tmp/shared-final-wheel-O0ODXr`). The follow-up
preserves declared LINK/SSBOND metadata after the final naming rewrite and
checks the actual reread covalent bond (coordination remains nonbonded).
An exact insertion-code substitution with upstream restraint ownership and
the 1CRN whole-phenyl regression have executable tests in
`tests/test_prepare_chemical_backend.py`.
At the declared-link follow-up, all 105 focused tests passed; the slow lane
passed 33/34, with optional PSI4 unconfigured. A separate attempt using
`~/micromamba/envs/psi4` failed import preflight (its interpreter lacks
`psi4`), so the remaining slow test is not a pass. CLI/GUI schema checks,
ruff and the strict mypy targets passed.

Date: 2026-12-01. Status: WP0–WP2E, bounded WP2F complete-selected-H, WP2G
joint-sp3-H, WP2H planar-N/thiol and WP2I declared PRO/HIP controls checked;
WP2J all20 source coverage and WP2K fragment-grid/steric ranking are case-tested,
not native-quality qualification. Earlier WP2I fast suite passed (3754); latest
continuation checks are recorded below. WP2F's large combined slow-inclusive
check has now passed on `9c0705f`; the two historical timeouts remain
unexplained (see [integration closeout](#wp2f-current-branch-integration-closeout)).
General
reconstruction and scientific acceptance remain
incomplete. This document is the **starting point for
future reconstruction work**, not a claim that a universal tool has shipped.

For the matched real-complex error queue and subsequent fixes, see the
[7X35 terminal PLM and legacy water results](../research/matched-prepare-real-complexes.md#terminal-plm-carbon-and-legacy-water-2026-12-08).
7X35 passed full saved-system readback. The subsequent
[coordination and linked-component readback](../research/matched-prepare-real-complexes.md#coordination-occupied-states-and-linked-component-readback-2026-12-08)
includes the 1E7H **internal** methylene controls, the 28-run comparison,
explicit occupied-state controls, and a separate GLYCAM source-identity bundle.
Do not count linked local proposals or the GLYCAM hybrid as public ff19SB
successes. Explicit GLYCAM and the 1JST deposited-ATP model now have public
routes. For fragment/occupancy decisions, the held-out readbacks and the
remaining limits see [public explicit states](../research/matched-prepare-real-complexes.md#public-explicit-state-replay).
Deoxy His–Fe parameters, the experimental ATPγS state and conflicting
observed geometry remain outstanding.

[Independent TRP selector and ring sampling results](chemical-reconstruction-trp-four-source-test.md):
0/4 in the first new series; 5/5 enrolled in the separately screened series.
Prioritizing the χ1 family worsened two selections. Expanded rigid indole
orientations improved one frozen selection and worsened one; at 2LZM the
remaining ranking error occurs within the correct χ1 family.

[Matched contact packing](chemical-reconstruction-trp-contact-packing.md)
recovered the historical 2LZM orientation. On four newly evaluated TRPs,
attraction improved 1HNG but displaced an accurate 1REI pose.
The same selector brought no exact-name improvement on eight new PHE/TYR
sites. Frozen geometric selections passed common geometry on 12/12 across
the four proteins, versus 1/12 for the seeded PDBFixer heavy-only comparator;
the comparator still gave lower rounded RMSD at two TYRs. The full legacy
pipeline was not compared.

[Retained-Cβ reconstruction](chemical-reconstruction-observed-cb.md) passed
12/12 paired PHE/TYR/TRP masks without moving observations. Distal exact-name
RMSD improved on nine sites, with median paired change −0.026 Å. Observed
ring atoms remain a separate unsupported placement problem.

The [one-observed-ring-atom private follow-up](chemical-reconstruction-observed-cg.md)
placed the named CG of the intact body at its measured coordinate on all
twelve sites. Ten distal RMSDs improved. With two observed ring atoms,
CG/CD1, none of the retained bodies has exactly the measured edge length:
the one-point rigid placement result cannot be extended unchanged.

The [two-observed-atom experiment](chemical-reconstruction-observed-edge.md)
fit only missing atoms with measured CG and CD1 held exactly fixed. It passed
12/12 paired sites, including four fused TRPs; median distal RMSD was 0.137 Å
versus 0.373 Å for the earlier CG-only result on the same atoms.
On [nine transfer sites with matched anchors](chemical-reconstruction-edge-transfer.md),
direct axial scaling also passed 9/9. Least squares changed the paired RMSD
by a median −0.0014 Å; there was no coverage gain on this edge pattern.
On [nonadjacent and distal anchors](chemical-reconstruction-ring-chords.md),
plane sampling improved the 12-site distal transfer median from 1.672 to
0.249 Å without increasing coverage. Three exact-name choices worsened;
same-pose ring-side exchange diagnoses naming ambiguity and remains secondary.
A [separately approved prospective naming experiment](chemical-reconstruction-phenyl-naming.md)
applied a post-selection χ2 convention only to fully generated phenyl side
names. Seven of ten improved and three were unchanged under strict exact-name
scoring; one deposited naming/geometry mismatch remained. Research only.
That result **did not generalize** in the [mask-transfer and independent
replication](chemical-reconstruction-naming-mask-transfer.md). Constructed
±90° poses admit frame-dependent labels, and even rounding-certified exchanges
worsened four distal-mask replication sites while improving just one.
Do not treat the original ten-site improvement as support for default naming.
[Local χ1 searches and fixed-pool shortlist controls](chemical-reconstruction-local-chi1.md)
separate within-family sampling from wrong-family selection. A better
alternative in a list is not better single-pose accuracy.
[Prospective labeled alternatives](chemical-reconstruction-pose-alternatives.md)
covered a closer exact-name pose on six of eight enrolled sites (24 screened).
Five gains were essentially exchanges of the names on a phenyl ring. Only
1PYP TYR2 improved over plain top three, via the other χ1 family. Do not
count alternative names as independent physical conformers.
The private alternative runner now groups PHE/TYR planes modulo 180° on
the seeded grid and records the coupled name exchange as metadata. Eight
historical sets were reclassified; the next five-structure screen admitted
0/15 sites and provides no independent accuracy evidence.
Two later physical-pose screens and fixed-role χ1 follow-ups are recorded in
the [pose-alternatives study](chemical-reconstruction-pose-alternatives.md).
The compatibility catalog scored eight new sites in four previously admitted
structures (15 screened). Local χ1 sampling lowered primary median physical
RMSD there, but not on the separate eight-site transfer control. Selection
can discard a better retained original. Do not promote the local policy.
The contact-well veto on local χ1 changes did not resolve this on ten
prospectively selected sites (12 screened): three vetoes prevented one
loss but also suppressed two gains. See the primary-only comparison in
the same study; retain unmodified primary selection.
Series 05 added nine different sites: full and half χ1 steps both improved
three, with no change on six. The half-step was not consistently better.
Post-hoc continuous-axis and full-pool bounds separate wrong χ1 direction,
wrong family and wrong TRP χ2. The research-only within-family χ2 bin ranking
recovered 1TRI TRP90 but displaced other accurate rings. No public selector
or licensed-data integration is qualified.
Joint indole χ1/χ2 sampling around two opposed faces generated closer
candidates at every admitted second-occurrence replication site (4/5
screened), but the selected primary improved only once and worsened twice.
Retaining the original primary protects it; the small returned sets still
missed useful alternatives on three of the four. The regional contact
and donor controls did not establish a reliable primary selection rule.
Ranking the same accepted poses by distance to a separately rebuilt, masked
PDBFixer template also failed to transfer. Templates returned at 15/17
sites; two chirality refusals are retained. The nearest eligible pose had
higher median error than the frozen joint selector in each paired panel.
A separate retained-primary diagnostic chose up to two alternatives to cover
the candidate geometries evenly. Compared with returning the local winners,
the best returned pose improved twice, worsened nine times and tied six times.
No change to the shortlist policy.
On the 17 retained joint TRP sites, incorrect choice between opposed ring
orientations accounts for substantial error at just three sites (1TRI TRP90,
1HNG TRP7 and 1LZA TRP62). Comparing each orientation across matched local
offsets recovered the original 1LZA pose but lost the useful 1PYP TRP99 flip.
Keep this retrospective attribution separate from prospective evidence.
On the same TRPs an independent rigid replay reproduced all 297 eligible
raw poses. Even at both deposited torsions the ring centroid remained
displaced; it accounted for 82–85% of panel ring mean squared error, vs
0.4–2.0% for internal shape. The next geometric question is where that
displacement enters between the observed backbone and the ring attachment.
These reference-assisted diagnostics do not establish a placement rule.
Attachment-frame replays localize much of the remaining error to CA–CB–CG
bending once the CB frame and both torsions are reference-matched: changing
the bend alone improved 16/17 sites, whereas correcting CB–CG length had
little effect on the panel medians. Both starts used 109.44°; native angles
were not universally larger. ff14SB's independent TRP parameter is 115.6°.
A masked retrospective test used generated anchors and unchanged eligibility
checks. All four passed; three gains and one loss left median RMSD essentially
unchanged (0.856 → 0.854 Å). Do not infer prediction accuracy from the
reference-assisted transfers or replace the current angle authority.
**Final masked bend transfer is complete.** Two of five third-occurrence
slots admitted, both proposals passed geometry, and exact-name median RMSD
worsened from 1.995 to 2.046 Å. Together with the four-site retrospective
control this closes the fixed-115.6° study without adoption. The original
primary, physical-alternative policy and production defaults remain intact.
This closes the aromatic pose comparison, not general engine qualification.

**Aromatic heavy→H integration:** the [private handoff and masked transfer](chemical-reconstruction-aromatic-h.md)
passed at all nine sealed full-sidechain primaries and both masks at three
transfer sites (six of twelve predeclared transfer arms; six absent).
Generated heavy coordinates remain role-labelled and fixed at PDB precision
while H is proposed. All 15 scored arms independently passed readback of
heavy geometry, H geometry, conditional CIP, provenance and pair coverage.
TRP with a retained CB had no transfer case in that panel. A subsequent
predeclared two-site fixed-CB TRP check passed at 1LZ1 TRP64 and 2LZM
TRP158. The 17 executed arms across the three panels cover all three
aromatics under both masks; this closes the bounded handoff check.
With a partially observed ring (fixed CG or fixed CG/CD1, always fixed CB),
all 24 historical arms passed. At eight new sites both heavy poses passed,
but only 14/16 combined arms passed. At 1TRI TRP170 both failed the same
generated HA angle, despite sub-0.12 Å heavy RMSD and correct conditional
CA chirality. Retain the rejection; heavy accuracy is not complete-H validity.

**Natural damage, private file-to-staged control.** Before running: use every
naturally incomplete LYS in the pinned tracked 5J13 selected complex, one
target at a time with all other atoms retained. Exact source and masks are
frozen in `scripts/chemical_reconstruction_natural_lys.py`. No synthetic
withholding, no native RMSD, no cropping or updates to earlier sites' coordinates.
Declare LYS explicitly. Use unchanged source preparation, conformer search and
staged complete H. Record all five dispositions, including admission failures.
This tests actual input compatibility before proposing a `prepare` adapter.
All five 5J13 targets carry input H and were refused before construction:
`natural-LYS-01/complete.json` SHA-256
`4b6728153253e2ea4641fe0ab0157d2fe37a4abcff98ab8b580668e0729e2fb0`.
Retain them as input compatibility failures, without stripping H. Separately,
enroll all eleven incomplete LYS of the tracked 8CZ8 E input, including
terminal 299. Same method, no retries, exact inventory frozen before dispatch.
Ten interior sites passed conditional heavy + H geometry; E299 refused at
source admission. `natural-LYS-02/complete.json` SHA-256
`cbf78481a636be6a8c64410486744c641650e109ce2f3c5459e8126c17b07857`.
The ten runs were independently targeted in the same source, not a simultaneous
ten-residue repair. As a comparator, `prepare --backend legacy --keep-water
--atom-naming standard` exited zero on both full files and emitted PDB and
DatRecord sidecars. All sixteen LYS had CG/CD/CE/NZ in the saved PDBs.
On 8CZ8 legacy reported a whole-topology H template mismatch at GLY and
used its protein-only fallback. Commands, logs, status and outputs are in
`tmp/chemical-reconstruction-cycle-solver-v1/natural-LYS-legacy-01/`.
No native accuracy comparison is possible for genuinely absent atoms.

**Decision gate for offering an opt-in backend:** keep the reference path
private until a file-level trial identifies every missing site before writing,
binds its chemical state, composes independently admissible repairs without
moving observations, rechecks new cross-site contacts, and independently reads
the PDB/DatRecord pair back. Test the same operation on independent full
files against legacy, with failures and unsupported states included in the
denominator. A successful site in a rejected file is not a publishable result.
Next priority is retaining existing H at the target (5J13), and explicit
terminal authority or a whole-file refusal (8CZ8); do not run more single-site
aromatic ranking cohorts to answer this file-level question.

**Immutable-H and paired file controls, frozen before dispatch.** On the same
five natural 5J13 LYS, measure exact H inventory against declared LYS, graph
parents, parent availability, and observed bond lengths, without a constructor.
Classify complete versus partial observed sibling groups. No source-H removal,
replacement or electron-to-nuclear length conversion.

For a distinct prospective composition trial, use the tracked 1PGB A4/A10
and 1CSP A5/A7 LYS pairs. Mask CG/CD/CE/NZ simultaneously at both sites;
omit the stale MASTER count from the derived file, retain all other records.
Inventory all canonical residues, and refuse publication unless every damaged
residue is covered. Apply the unchanged declared LYS search and complete-H
audit separately in that same damaged source. Reject additional inter-site
generated pairs closer than 0.7 Å (existing generated policy), and require
unchanged source records, exact generated coordinates and DatRecord identities
on disk readback. Run legacy on both identical inputs including rejected files.
These are synthetic masks in independent folds, not genuine missing-atom or
whole-file protonation evidence. No replacement sites or changed tolerances.

**Decision: do not offer the backend yet.** All 18 source H on the five 5J13
LYS have recognized names, an observed heavy parent and complete observed
sibling groups. Counts at A59/A95/A136/B161/B191 are 4/2/2/2/8. All 18
observed X–H lengths are shorter than the staged targets by 0.119–0.150 Å
(backbone N–H uses the amide override, carbon uses the CCD). The existing
fixed-bond allowance is 0.100 Å. This is a fixed–fixed inconsistency: no
choice of generated coordinates can correct it. Input H coordinates need
not be experimentally determined; the discrepancy alone does not establish
their origin. Retain the refusal. Supporting such inputs would require a
separately justified observed-H geometry convention, not a wider tolerance
on generated H. Full canonical-heavy inventory of these natural files was
62 missing atoms in 20 residues (5J13) and 154 in 36 (8CZ8).

Paired file control `tmp/chemical-reconstruction-cycle-solver-v1/file-LYS-01/`:

| Input | Private file decision | Private / legacy held-out heavy RMSD, Å |
|---|---|---|
| 1PGB | One pair published; 8 heavy + 26 selected H, source records byte-identical; 289 cross-site pairs, closest 17.341 Å | A4: 3.223 / 1.619; A10: 2.676 / 2.439 |
| 1CSP | Refused before construction: in addition to the two masked LYS, GLU3/21/36/66 each naturally lack four heavy atoms; no private pair | A5: — / 1.353; A7: — / 2.504 |

Both legacy jobs exited zero with all inventoried missing heavy atoms present
in the PDB and recorded in `.dat`; no native RMSD for the naturally absent
GLU atoms. The private pair is a selected-residue construction, not a
fully protonated `prepare` product. The passing pair is well separated, not
a dense-contact validation. Independent disk readback refused a changed
source record, changed generated coordinate and omitted sidecar entry in
three separate copies. Run `python -m scripts.chemical_reconstruction_file_controls_verify
tmp/chemical-reconstruction-cycle-solver-v1/file-LYS-01` for pinned readback.
Private output PDB/DatRecord SHA-256:
`d29df64ffa9033bcd0bf5823b3eea2f8dde2ecb9d156695a1947fcaee6dc89fe` /
`8a0658cf5b788d2ae11e315033eabb8244f28fe611abe48b67d73d491ff7ab47`.

**Private file-driver control.** The charged GLU trial on the old 1CSP
damage ledger refused all four glutamates because CCD GLU and the declared
anionic polymer atom/bond inventories do not match. Keep that refusal; the
driver offers LYS only until there is an appropriate GLU geometry authority.
For ligand heavy-atom repair reuse the isolated Class A CCD constructor. Freeze
three workflow checks: acetate from its pinned template with CH3 omitted;
the same acetate translated outside the damaged 1PGB A4/A10 fold; and a
missing-CCD control. Retain all other coordinates and original CONECT records,
check newly written CCD bonds and include all generated atoms in one `.dat`.
These synthetic ligand coordinates test file integration, not pose accuracy.
Follow-up deposited-complex control: 1STP withhold only BTN A300 O3 and
its incident CONECT endpoints; omit MASTER from the derived damaged file.
Retain all other coordinates and links. Original PDB SHA-256
`6fbb3d5c324e717fe7284703426e74ea58191431720daab1b2faa0bbb6430f30`;
BTN CCD `9fff069dc9e0387d49c3ef62cab0867a10dae56274931a779fb87f377b9c11ea`.
Use the unmodified Class A policy; no alternate pose or site upon refusal.
Frozen rigid experiment closed with an anchor-RMSD refusal. Separate
retrospective hypothesis on the same saved input: for one neutral terminal
O doubly bonded to a C with two observed single-bond neighbours, construct
from the local CCD bond length and two CCD angles. Require raw and rounded
whole-graph bond/stereo/clash checks and both generated angles within 5°.
Keep all observed atoms fixed. No thresholds fitted to O3; not an independent
replication. This explicit private flag does not change `reconstruct-component`.

The acetate-only control added CH3; the mixed control added that ligand C,
eight LYS heavy atoms and 26 selected LYS H, all recorded in the same `.dat`.
Omitting the CCD refused the file without an accepted pair. The separate local
1STP trial passed and restored O3 at **0.072 Å** fixed-frame distance from the
withheld deposited coordinate. All 1,000 retained atoms stayed fixed. This is
one carbonyl in a previously examined site, not general ligand accuracy.
Evidence: `tmp/chemical-reconstruction-cycle-solver-v1/mixed-file-driver-01/`.

From the repository root in the scientific environment, the private driver is:

```bash
python -m scripts.reconstruct_missing_atoms input.pdb new-run \
  --states LYS --ccd BTN /path/to/BTN.cif "$BTN_SHA256" --local-carbonyl
```

Omit `--states` for ligand-only damage, and `--ccd` for protein-only inputs.
Repeat `--ccd` for different isolated ligand IDs. Declare protonated LYS only
when justified. The input is never overwritten. Read `decision.json` for the
per-site result; only `accepted/output.pdb` and `accepted/output.dat` are the
completed pair. An existing run directory cannot be reused. Ligand output is
heavy-only. Source ligand H/disorder, unprovided authority, linked/metal
chemistry and unqualified peptide states refuse. MASTER atom and CONECT counts
follow insertions; numbered TER records reserve their serials.

**Separate declared anionic GLU trial (before dispatch).** Use an explicitly
derived ideal graph: remove sidechain HE2, map the pinned acetate C/O/OXT
geometry and formal charges to CD/OE1/OE2 using CG as the methyl-direction
anchor and OE1 as the plane reference. The attachment carbon and the entire
backbone retain the original CCD GLU ideal geometry. This is a fragment-based
state hypothesis, not a deprotonated GLU structure deposited in the CCD.
Check the full RDKit valence/CIP witness and Amber19SB GLU inventory before
proposing atoms. Re-run the same six 1CSP sites with the frozen search and H
checks; separately withhold both OE atoms of the first interior GLU in 1PGB
chain A. No replacement upon refusal, no H-based heavy reselection. Keep the
neutral GLH and historical unchanged-graph GLU routes distinct.

All six 1CSP arms passed together (24 heavy, 50 selected H, unchanged 537
source atoms, 2,249 inter-site generated pairs, minimum 3.652 Å). No native
score exists for the four natural GLU masks. Exact-name heavy RMSD of LYS5/7
was 2.524/2.315 Å vs legacy 1.353/2.504 Å. On 1PGB GLU15, two heavy and six H
passed, with both exact and symmetry-aware OE1/OE2 RMSD 0.918 Å vs legacy
0.709 Å. `tmp/chemical-reconstruction-cycle-solver-v1/glu-file-01/verification.json`.

**Prospective analogue transfer:** use the identical acetate frame for explicitly
declared ASP (CG/CB/OD1/OD2 removing HD2). Withhold OD1 and OD2 at the first
interior chain-A ASP in the full 1PGB and 1UBQ files. Keep every other atom,
including any unrelated natural damage. Same search, audit, tolerances and
comparison to legacy; no substituted targets. Preserve the unchanged-graph
ASP/ASH historical controls.

Both ASP trials passed (two heavy + four H each; source and generated-only
DatRecord independently checked). Fixed-frame OD1/OD2 RMSD, private vs
legacy: 1UBQ ASP21 **0.445 vs 1.812 Å** (symmetry-aware 0.445 vs 1.524);
1PGB ASP22 **0.321 vs 0.276 Å** (unchanged under symmetry). Both file
drivers used the same damaged inputs and kept water. Evidence:
`tmp/chemical-reconstruction-cycle-solver-v1/asp-file-01/verification.json`.
The private driver now accepts `--states LYS GLU ASP` as explicit declarations
at damaged sites. No pH-based selection, native H accuracy, cross-residue
superiority or public integration follows from the file controls.

**Private sidecar continuation control.** Start from the accepted 1PGB GLU15
PDB/DatRecord in `glu-file-01`. Retain that exact `.dat` and all GLU15
coordinates; remove only observed ASP22 OD1/OD2. Run the file driver once
with declared ASP. Check all inherited identities, new ownership, unchanged
source records and the restraint keys consumed by minimize. This is a pipeline
handoff on previously examined sites, not another pose-accuracy trial.
Dangling, duplicate, chemically incompatible and ambiguous sidecar ownership
must refuse before publication; an upstream variant conflicting with a
damaged target's declared state must not be silently overwritten.
For a separate downstream smoke, take a copy of the exact accepted pair and
call the normal `minimize --no-solvent --keep-water --max-iter 25
--atom-naming standard` CLI without an explicit `--dat` or `--rebuild-h`.
Report the actual restraint resolution, any fallback, and whether a final
PDB was written; this bounded run is not an MD or native-accuracy benchmark.

The private driver now reads the adjacent upstream sidecar once, pins the bytes
in `decision.json`, and binds every prior atom to exactly one source atom by
case-sensitive chain, residue number, insertion code, name, residue name and
element. The accepted sidecar includes both stages' restraint keys; the report
counts newly added and inherited atoms separately. Existing Homology template
and chain metadata, variant declarations and removed residues are carried
forward. Prior ownership does not grant permission to move input coordinates.

On the frozen 1PGB trial, 464 source atoms stayed fixed through reconstruction.
All eight GLU15 entries survived; ASP22 added two heavy atoms and four H.
The independently loaded sidecar matched exactly the union of 14 identities.
`minimize` autodetected the sidecar, added H for the remaining 54 protein
residues, ran both phases without a reported fallback, and wrote 927 atoms.
On reloading that PDB, all 14 restraint keys resolved and `assert_all_l`
passed. This confirms consumption of the file pair for one protein; further
H completion by `minimize` was necessary. Evidence and full CLI log:
`tmp/chemical-reconstruction-cycle-solver-v1/sidecar-01/`.

**Whole-protein protonation gate, frozen before dispatch.** Use the exact
1PGB `sidecar-01/run/accepted` pair at pH 7 with ff19SB and TIP3P, retaining
waters. Run PROPKA and Reduce on the heavy-complete checkpoint, keep all
input coordinates including existing H, and add only absent H. Before
publication load the rounded file and call `ForceField.createSystem` with
no intervening H placement. Verify the input bonds and H ownership through
readback. Transfer file: tracked `protein_context/5j13_selected.pdb` (three
chains, eight declared disulfides, natural incomplete residues); compare
file disposition to legacy on identical input and inspect the legacy output
for direct system creation and disulfide retention. This file is independent
of 1PGB but its natural damage was previously inventoried. No masking,
cropping, site replacement or silent delegation of refused targets. Ligands
are a separate parameterization problem, outside this protein/water gate.

The private driver exposes this stage as `--whole-protein-ph 7`. On the
1PGB checkpoint, the first trial refused a sub-PDB-precision difference in
OpenMM's fixed coordinates. The second checked at PDB precision but refused
eight H geometry findings on readback. Both decisions remain under
`tmp/chemical-reconstruction-cycle-solver-v1/whole-H-1PGB-{01,02}`. The
revised path copies original atom records and fits only fully generated water
H pairs to the loaded TIP3P constraint lengths. Trial `whole-H-1PGB-03`
passed: 24 waters fitted, 470 fixed atom records unchanged, 457 new H,
471 total restraint identities including 14 inherited. A separate read of the
published PDB produced a 927-particle ff19SB/TIP3P system directly. This
measures system construction, not experimental H accuracy or reproducibility.

The frozen 5J13 transfer refused before protonation: the three declared
states do not cover all 20 incomplete residues. No accepted output. The
retained legacy preparation of the same input preserved all eight deposited
disulfides on readback but direct system creation with these XMLs failed at
SO4. Do not remove the sulfate to count this as a pass. Evidence:
`whole-H-5J13-01` and `natural-LYS-legacy-01/5j13_selected` under the same
run root. Neither arm establishes ready-to-simulate transfer to this complex.

Follow-up, same intact legacy 5J13 output: ran this branch's `dvbfixer
parametrize` on its B301 sulfate with `-n SO4 --net-charge -2 -c resp
--qm-engine pyscf --keep-intermediate`. `scripts/chemical_reconstruction_sulfate_system.py`
converts the resulting five-atom prmtop to a supplemental OpenMM XML and
checks direct system construction with ff19SB/TIP3P. All 8,327 particles
were included; B301/B302/B303 each retained four S–O bonds, no external
bonds and charge −2 within 0.0001 e. No coordinate edits or additional
hydrogen placement. Artifacts: `tmp/chemical-reconstruction-cycle-solver-v1/sulfate-param-02/`.
This resolves the missing sulfate template on the legacy-prepared checkpoint;
the private heavy-stage refusal on the deposited file still stands. No MD
or sulfate interaction accuracy benchmark was run.

Prospective integrated prototype: keep complete deposited 1CTF, remove
only ASP A55 OD1/OD2. Declare anionic ASP, pH 7 and the retained
`sulfate-param-02/SO4_mol.prmtop`. Require the actual private repair,
full H stage, exact sulfate bonds/charge, direct system creation from the
published XML/PDB and union of all additions in the sidecar. Compare the
same mask to legacy. No removal of solvent, sulfate or failed sites.
For 5J13 dispatch all 20 frozen rows using the same staged controls, including
the additional explicit ARG/ASN/GLN/LEU/MET/THR states; no masking of observed
H or change to the selection rules. Report individual refusals.

Both the transferred sulfate parameters and a fresh GAFF2/PySCF RESP run
passed on the 1CTF mask, starting from the same damaged input. The private
single-command entry point from the checkout is:

```
python -m scripts.reconstruct_missing_atoms INPUT.pdb NEW_RUN_DIRECTORY \
    --states ASP --whole-protein-ph 7 --parametrize-sulfate
```

In the scientific environment this runs the existing `dvbfixer parametrize`
backend on the first intact full-occupancy sulfate. Alternatively pass
`--sulfate-prmtop PATH` for a precomputed sulfate dianion template. Use the
published `accepted/SO4.xml` alongside ff19SB/TIP3P when loading
`accepted/output.pdb`. These flags support complete isolated sulfates only.
The retained inputs, intermediate proposals, parameterization log and outputs
are in `tmp/chemical-reconstruction-cycle-solver-v1/integrated-1CTF/`.
In the transferred-parameter run, all 552 fixed records survived unchanged;
two missing ASP oxygens and 642 H were independently matched to `.dat`.
Fresh OpenMM readback gave 1,196 particles, one intact sulfate at charge −2
and finite Reference energy. Held-out exact-name RMSD was 0.365 Å versus
1.830 Å for legacy; the outputs have different total particle counts, so the
potential energies are not comparable. This is one controlled accuracy case.
On the original 5J13, all 20 enrolled sites reached an explicit
`target-measured-hydrogen-geometry-unqualified` refusal
(`integrated-5J13/decision.json`); the prototype did not delete H, switch to
legacy, or publish a partial system.

**Heavy-atom coverage recheck (2026-12-05).** At one internal chain-A residue
of each type per panel, physically delete each canonical heavy atom in turn,
then separately delete the entire sidechain (GLY has none; ALA repeats its
CB mask). `scripts/chemical_reconstruction_heavy_recheck.py` freezes the
enrollment before reconstruction and checks the file driver's heavy-stage
selection, source transport, rounded geometry and exact-identity holdout
error. This bypasses the CLI state allowlist for research; it does not
qualify all states for whole-file repair. ASP/GLU are anionic; HIS is HIP.
The first panel used 1UBQ plus 1FR2 for CYS/TRP/MET (no interior MET in
1UBQ). The second used intact 1TIM for all 20, independently of selection
in the first panel. No substitutions for failures within either panel.

| Mask | 1UBQ/1FR2 | 1TIM | Median exact-name RMSD, passes only |
|---|---:|---:|---:|
| Single sidechain atom | 23/87 | 34/87 | 0.083 Å |
| Whole sidechain | 16/19 | 19/19 | 0.984 Å |
| Single backbone atom | 14/80 | 20/80 | 1.248 Å |

Across both panels: N 0/40, CA 2/40, C 0/40, O 32/40. A geometry pass
can still be far from the deposited coordinates (whole-sidechain RMSD up
to 4.059 Å). 1FR2 refused at the source-metadata gate. The dominant
single-sidechain failure in both panels was baseline raw/rounded geometry;
do not infer arbitrary missing-subset support from whole-sidechain passes.
All 372 masks, outcomes, coordinates and scores are in
`tmp/chemical-reconstruction-cycle-solver-v1/all20-heavy-recheck-{01,1TIM}/`.
No H stage, terminal OXT or legacy comparator in these site-level scores.

Separately, on a private copy of pinned 5J13, remove exactly the 3,807
protein H records, saving them verbatim and retaining every other record.
No CONECT/LINK/ANISOU/MASTER records needed rewriting in this file. Re-run
the same 20 damaged sites with the sulfate prmtop: 12 passed staged repair;
four terminal targets lacked two peptide neighbours and four interior
targets had broken/ambiguous peptide ports. Whole-file refusal, no accepted
pair. `tmp/chemical-reconstruction-cycle-solver-v1/5J13-protein-H-rebuild-01/`.

Next private heavy-only trial: retain the exact H-stripped 5J13 checkpoint
and all 20 sites. With intact observed N/CA/C/O allow sidechain construction
at a boundary using only positively observed peptide bonds; no boundary H
or terminal chemistry assignment. Refuse ambiguous boundaries and any
subsequent whole-system topology inventing a long peptide bond. For single
sidechain holes, keep a passing grid prediction first, otherwise try one
local template fit constrained by the surviving one-/two-bond neighbours.
Keep the existing raw/rounded geometry gates. Repeat both frozen all20 panels
and retain primary results separately; these are retrospective comparisons.

`--sidechain-only` in the private file driver ran the 5J13 trial. All
20 sites passed the heavy stage. Independent disk readback confirmed
4,110 unchanged input atom records plus exactly the 62 intended heavy
atoms in the `.dat`, including the eight previously refused sites.
No observed peptide bond across a gap is presumed during sidechain fitting.
The checkpoint is `boundary-5J13-01/heavy-stage/checkpoint/output.{pdb,dat}`
under `tmp/chemical-reconstruction-cycle-solver-v1/`. Whole-file protonation
refused before adding H: OpenMM inferred four C–N bonds across missing
segments (A61→64 5.20 Å, A114→133 28.60 Å, C140→147 12.31 Å, C197→204
10.39 Å). No final system; recovering sidechains does not recover the gaps
or establish chemical termini at their flanks.

Across the two unchanged all20 panels, accepted singleton sidechain masks
increased from 23 to 45 of 87 (1UBQ/1FR2) and from 34 to 60 of 87 (1TIM).
The 48 additional rounded proposals had median exact-name displacement
0.045 Å and maximum 1.241 Å. No previously accepted coordinate changed.
Whole-sidechain and backbone results are unchanged. Remaining singleton
failures include geometry/stereo constraints, admission and metadata.
See `sidechain-only-recheck-{01,1TIM}/results.json` in the same run root.

**Matched PDBFixer comparison.** `scripts/chemical_reconstruction_pdbfixer_recheck.py`
ran PDBFixer 1.12.0 (OpenMM 8.5.2 CPU, one thread, repository seeded retry)
on the exact same 372 damaged inputs. No non-target repairs, missing sequence
insertion, terminal OXT, H placement or downstream minimization. Fixed-frame
exact-name RMSD after rounding to PDB precision; ≤1 Å counts as a pose hit,
including refusals in the denominator. This threshold is not a geometry or
chirality certificate. Some PDBFixer retries exhausted with chirality/clash
warnings, and their returned coordinates are included.

| Mask | Prototype returned / hits | PDBFixer returned / hits | Total | Paired median RMSD (prototype / PDBFixer, Å) |
|---|---:|---:|---:|---:|
| Whole sidechain | 35 / 19 | 38 / 8 | 38 | 0.984 / 2.202 |
| Single sidechain atom | 105 / 97 | 174 / 133 | 174 | 0.063 / 0.428 |
| Single backbone atom | 34 / 15 | 160 / 135 | 160 | 1.248 / 0.867 |

Paired medians use only cases with predictions from both methods. Both
reconstructors also completed 62/62 natural missing heavy atoms across
20/20 damaged sites on the same H-stripped 5J13 (PDBFixer output reloaded,
zero D-Cα); absent deposited reference coordinates preclude pose scoring.
Per-case positions and scores: `pdbfixer-recheck-{01,1TIM}/scores.json`
under the same run root. These two panels are not a population-wide ranking.

**Geometry-only readback.** `scripts/chemical_reconstruction_geometry_comparison.py`
scores the saved PDB-rounded coordinates without pose error. Inspect only
metrics involving a rebuilt atom: declared bond/angle deviations (0.10 Å,
12°), ordered stereochemistry, template planar groups (0.05 Å), disulfide
length, peptide bond/angles/omega, and heavy-atom vdW overlap ≥0.9 Å
including water, excluding up to three bonded steps. The known source graph
defines connectivity for these controlled deletions. This is a local screen,
not full force-field relaxation, experimental validation or a whole-file
acceptance gate. Before refinement, passing prototype/PDBFixer/either:
whole sidechain 34/9/36 of 38, single sidechain atom 103/41/123 of 174,
single backbone atom 14/49/61 of 160. Total 151/99/220 of 372. The unaltered
deposited control passed 346/372. The same saved-output local check on the
natural 5J13 masks passed 19/20 prototype (B GLU215 severe overlap) versus
4/20 PDBFixer. Both had supplied all atoms. Cross-gap false peptide bonds
are separate whole-system failures. Evidence: `geometry-comparison-01.json`
and `geometry-5j13-comparison-01.json` in the same run root.

Frozen retrospective rescue trial: take the 372 saved candidate pairs in
order. Keep the first geometry pass (prototype, then PDBFixer). If neither
passes, locally minimize generated heavy coordinates only from each available
start in that same order, with declared CCD bond lengths, angles, planes and
stereo, observed topology, peptide geometry, excluded-volume contacts and a
weak displacement penalty. Bound each Cartesian displacement to ±2 Å.
Require solver convergence and both raw and PDB-rounded passes of the same
external audit. No source pose target, resampling, replacement or relaxed
criteria. On H-stripped 5J13 apply the same procedure with the complete
heavy checkpoint as context, then recheck all 20 sites on the composed file.

`scripts/chemical_reconstruction_geometry_rescue.py` executed that replay:
220 unchanged passes, 144 newly passing locally regularized predictions and
eight retained failures. Whole sidechain 38/38; single sidechain heavy atom
167/174; single backbone atom 159/160. Of 144 rescues, 20 used a private
start and 124 a PDBFixer start. This is bounded least-squares heavy-geometry
regularization, not an MD force-field minimum. The controlled rows reuse known
connectivity and existing candidates; held-out coordinates are never an
optimization target. No independent prospective success rate follows.
5J13 B/GLU215 passed after local regularization of the prototype start;
all 20 sites passed again on the final composed PDB. The file preserved
4,110 input atom records and the `.dat` matched exactly 62 additions.
See `geometry-rescue-01/{01.json,1TIM.json,5J13/accepted/}` below the same
run root. No whole-system H or missing peptide segment repair is claimed.

Prospective last-resort singleton trial on the eight retained failures:
search Cartesian PDB lattice points inside the intersection of named heavy
bond shells, starting coarse then subdividing down to 0.001 Å. Use the
unchanged independent local geometry validator. No deposited missing-atom
coordinate, movement of observations, relaxed tolerance or per-case branch.
Keep existing passes first. Distinguish exhausted computational budget from
a fully exhausted finite lattice with no admissible position.

Separate transfer control, before dispatch: first internal chain-A ARG, ASP,
GLN and GLU in tracked 1A3N. Test each distinct previously failing
residue/atom combination (ARG CA/CG/NH1; ASP OD1; GLN OE1/NE2; GLU OE1)
using lattice search alone, same geometry and 50,000-box budget, known
connectivity and all other coordinates fixed. No replacement sites.

All eight retrospective refusals found admissible coordinates without moving
any observation. The search took 17–12,469 boxes; 1TIM ASP29 OD1 was hardest
(8,451 full audits). Across both panels 372/372 saved proposals passed
independent geometry readback, and the 364 earlier accepted positions were
identical. The seven 1A3N transfer masks all passed without starting proposals
(21–313 boxes). Evidence: `geometry-singleton-lattice-01/{01.json,1TIM.json,
1A3N-transfer.json}`. This private rescue replay requires a known bond graph.
The finite-grid argument applies to one heavy atom with fixed neighbours;
it is not a guarantee of feasibility or runtime on arbitrary inputs. With a
budget, pending boxes yield `budget-exhausted`, not an infeasibility claim.

**Latest source-placement result (2026-12-01):** the private source-authenticated
FT1 and placement runners have completed three **synthetic** PHE/TYR/TRP
controls. See the [control results and retained manifest pins](chemical-reconstruction-source-placement-controls.md).
The [authorized eight-cell comparison](chemical-reconstruction-aromatic-comparison-results.md)
subsequently returned five verified selections, two TYR nonselections and one
TRP readback failure. Only 2CI2 TYR61 improved held-out RMSD over the prior
method. Preserve the frozen result, including the readback failure.
The [read-only follow-up](chemical-reconstruction-aromatic-placement-diagnosis.md)
separates ranking losses from missing accurate poses and diagnoses both TYR
nonselections. The corrected exact objective reader is a retrospective check,
not a revision of the frozen denominator.
The [fixed-pool ranking and TYR start controls](chemical-reconstruction-aromatic-ranking-results.md)
subsequently improved four of five historical choices (one singleton); on three
new lysozyme sites one improved, one worsened, one lacked any eligible pose.
Observed-context overlap alone explains the same choices. On both historical
TYR nonselections 12/16 geometric starts passed the full initial audits; this
is initial geometry, not solver convergence or held-out accuracy.
The separate [paired optimization follow-up](chemical-reconstruction-tyr-geometric-solve-results.md)
then accepted 16/16 final poses on each historical TYR failure. Ranked RMSDs
were 0.575 Å on 1CRN and 1.780 Å on 1TIM, already within 0.001 Å at initialization.
The [TYR transfer and no-optimization comparison](chemical-reconstruction-tyr-transfer-results.md)
recovered the separate 1AKI control and improved RMSD on both admitted new
sites (1UBQ and 1PGB); old and geometric optimized coverage each remained 2/3.
1BTA was refused before construction because of deposited target hydrogens.
The [PHE/TRP transfer](chemical-reconstruction-phe-trp-transfer-results.md)
covered all six independent sites before and after geometric-start optimization,
versus five old final selections. Accuracy improved on three of five matched
sites and worsened on two; 1AKI PHE3 improved separately.
The [two-site saved-pose diagnosis](chemical-reconstruction-phe-trp-loss-diagnosis.md)
finds a better-than-old TRP8 pose already present but ranked fifth. On PHE44
the closest geometric pose ranked third and still missed the old pose's accuracy.
The [fixed-pool union](chemical-reconstruction-aromatic-pool-union-results.md)
restored the old 1R69 PHE44 winner and preserved the other five geometric
selections. A research-only backbone-conditioned χ1 family selector made no
change on three retained TRP pools; both prospective full inputs were refused
at alternate-conformer admission before scoring.

**Current continuation:** **S0 metadata-only** graph/authority/boundary/rotation/
face compiler and independent saved-proof readback are implemented under the
unchanged [prospective plan](chemical-reconstruction-topology-embedding-v1.md)
and [control matrix](chemical-reconstruction-topology-embedding-controls-v1.json).
See [S0 validation](chemical-reconstruction-topology-s0-validation.json): 69 new
tests, 486 focused, 766 boundaries and 4,330 fast passes. Eight retrospective
aromatic metadata plans and 15 unqualified PRO records are NOT geometry results;
seven inherited no-problem slots remain explicit. No new coordinates/native cohort.
The [S1 numerical profile](chemical-reconstruction-topology-s1-v1.md) and
[exact ledger](chemical-reconstruction-topology-s1-controls-v1.json) remain frozen
at **e351f8b**. Its first private scalar-view/admission/coverage and independent
shape-predicate slice is now implemented; see
[validation](chemical-reconstruction-topology-s1-contract-validation.json).
The subsequent [intrinsic mechanism](chemical-reconstruction-topology-s1-intrinsic-validation.json)
is now implemented and synthetic-unit-tested: 35 new tests, with source starts/
placement still absent. Regular 5/6 unit inputs pass; BOTH fused inputs fail
metrics in both orientations under the unchanged profile. The subsequent
[read-only diagnosis](chemical-reconstruction-intrinsic-fused-diagnosis-v1.json)
finds a convex junction-angle chart obstruction: three normalized hard rows sum
identically to -5 (5/6) or -7 (6/6), so their exact analytic linearization is
infeasible in that chart. This is not global infeasibility or sole-cause proof for
SLSQP status 8. The subsequent [FT1 prospective amendment](chemical-reconstruction-intrinsic-face-tree-v1.md)
and [exact ledger](chemical-reconstruction-intrinsic-face-tree-controls-v1.json)
remain frozen at **9a322e1**. The first
[FT1 contract slice](chemical-reconstruction-intrinsic-face-tree-contract-validation.json)
is now implemented: private family/tree metadata and independent checks of PROVIDED
scalar/root/transport records, with 55 new tests and 623 focused passes. No FT1
initializer, complete root transcript, generated coordinates or optimizer calls.
The [next FT1 numerical unit slice](chemical-reconstruction-intrinsic-face-tree-unit-results.json)
is now implemented and exercised on nine synthetic graphs (50 labels). Fused
5/6 and 6/6 pass in both orientations, with final shared edges of 1.4 Å. The
three-face tree refuses both eligible labels before SLSQP: its shared edge 6–7
has strictly positive floating SAT overlap but exactly zero rational overlap
on the same saved coordinates. Preserve both refusals. A change to this
inherited shape predicate was subsequently evaluated as a separate
[v2 supplied-point audit](chemical-reconstruction-ft1-contact-v2.md) (see below).
Scientific numerical execution still needs separate approval/new snapshot.
Preserve all [diagnosis](chemical-reconstruction-aromatic-diagnosis-v1.json)/
[cohort](chemical-reconstruction-cycle-cohort-results-v1.json) negatives and fixed
source conflicts. Historical ambient mypy was 814; current is 815, exactly reproduced
by an old-codec/new-modules-excluded shadow baseline, with no S0 diagnostic delta.
Protocol **26dd7ed**, amendment **02978ee**, old evidence/gates and version 0.10.2
remain unchanged.

## 1. Persistent branch and authorization

- **Continue on `feature/chemical-reconstruction`.** It was created from
  `a7d41f9` (`research/openmm-upstream-report`), preserving the existing prototype,
  research scripts/tests, negative results and handoffs without cherry-picking.
- User explicitly requested one new long-lived branch, reuse of existing work
  and this handoff. **Do not create another branch/worktree for each experiment,
  milestone, handoff or session.** Use commits and versioned prospective protocols
  on this branch. Create/switch to a different development branch only if the user
  explicitly requests it. Inspect unrelated local edits before switching; never
  reset/stash/discard them automatically.
- Following the user's "start work" and subsequent "push and continue" instructions,
  WP0 `374158d` was pushed and WP1 continues on this same branch. No new scientific
  research cohort or production integration follows from this bounded implementation.
- No main merge, release, default-backend switch, dependency removal, installed
  OpenMM patch or automatic upstream publication follows from this handoff.

Original handoff setup scope (six files): this handoff and its validation JSON; discovery
updates in `AGENTS.md`, the historical PDBFixer handoff and the existing agent
task record; one narrow `.gitignore` entry for the retained QA artifacts. User's
direct handoff request authorizes these bounded changes.
WP0 documentation plan: shared-contract decision, this handoff update, task-map
discovery and a separate WP0 validation JSON, plus a narrow test-artifact ignore
entry. Pending links: none. The shared DTO/admission boundary now exists privately;
the coordinate engine and later architecture below remain proposed.

## 2. Actual objective and non-negotiable distinctions

The motivation is recurrent incorrect amino-acid stereochemistry during structure
preparation, plus hydrogen placement with invalid local geometry. The deliverable
is an own, maintainable, extensible reconstruction system — **not merely a
one/two-atom patch or another tool that rejects every nonprotein input**.

1. Reconstruct arbitrary admitted missing subsets, including **whole sidechains**;
   later cover missing backbone/true termini explicitly. Whole sequence gaps and
   loop modeling remain distinct owners, not implicit sidechain completion.
2. Make correct stereochemistry and H placement first-class requirements. Correct
   heavy-atom construction does not excuse invalid H or downstream damage.
3. Work against the **complete retained complex**: neighbouring chains, ligands,
   glycans, ions, solvent and covalent links cannot be removed just to pass.
4. Architecture must support nonprotein chemistry, not encode all chemistry as
   canonical protein residue names. Protein strategy can be the first adapter,
   but is not the architectural boundary or the final acceptance scope.
5. "Any chemistry" means extensible graph/authority/strategy support, NOT guessing
   an unknown molecule from incomplete coordinates. Missing or ambiguous chemical
   authority must be reported explicitly.
6. Distinguish **retain/read**, **assess missing atoms**, **reconstruct**,
   **assign protonation/place H**, **parameterize** and **minimize**. Passing one
   does not imply the others; an unassessed component is not "complete".

Primary acceptance is correct specified stereo, nondegenerate bond/angle geometry,
identity/observation preservation, clash handling and chemistry/defect coverage.
Held-out conformational accuracy and cost remain important secondary measures;
they must not replace the stereo objective or be used to select/tune an algorithm
after reference coordinates have been inspected. Our own code gives control, not
automatic reliability or lower maintenance cost.

## 3. Reuse map: code exists, broad qualification does not

| Existing owner | Reuse | Current limit / caution |
|---|---|---|
| [`domain/structure_identity.py`](../../src/dvbfixer/domain/structure_identity.py) | `ComponentInstanceRef`, `ExactAtomRef`; chain case, model, insertion code, altloc and occurrence | Do not collapse to chain/resnum or truncate identifiers |
| [`protein_completion/contracts.py`](../../src/dvbfixer/protein_completion/contracts.py) | Immutable source-bound observations, exact missing mask, additions/attempts/outcomes | Residue/name-oriented bounded protein contract, not a generic chemistry graph |
| [`protein_completion/geometry.py`](../../src/dvbfixer/protein_completion/geometry.py) | `l_cb`, internal-coordinate `extend`, two-anchor cone solver | Illustrative fixed geometry, NOT a calibrated universal geometry library |
| [`protein_completion/service.py`](../../src/dvbfixer/protein_completion/service.py), [`validation.py`](../../src/dvbfixer/protein_completion/validation.py) | Generated-only proposals; independently measured geometry, stereo and ownership rejection | ALA/SER/free CYS/VAL/THR scope with explicit missing-backbone, occupancy, metal and link refusals; not all20 amino acids |
| `protein_completion/{source,links,cohort,branched_source,anchored_source,mixed_cohort}.py` | Exact source projection, declared links, fixed-partner solving and bounded joint alternatives | Small supported cohorts; neither whole-complex chemical inventory nor a general packer |
| `protein_completion/{evidence,mixed_evidence}.py` | Retained failures, semantic replay, identity/digest checks and manifest-last publication | Preserve old kinds/revisions; do not widen existing readers silently |
| [`domain/nonprotein_reconstruction.py`](../../src/dvbfixer/domain/nonprotein_reconstruction.py) | Chemical graph/atom/bond/state/authority contracts, external links, explicit outcomes | Current graph data include ideal positions; not yet a complete shared constraint engine |
| [`nonprotein_reconstruction.py`](../../src/dvbfixer/nonprotein_reconstruction.py), [`ccd.py`](../../src/dvbfixer/ccd.py), [`pdb_component_reconstruction.py`](../../src/dvbfixer/pdb_component_reconstruction.py) | Pinned-local/user authority, Class A isolated-component reconstruction and exact source-preserving materialization | Existing opt-in capability; linked B/C chemistry, flexible closure and metal/redox solving are not covered; not automatic prepare fallback |
| [`ffutils/geometry.py`](../../src/dvbfixer/ffutils/geometry.py) | Existing stereo/H diagnostics, seeded rebuild wrapper and fail-closed errors | Emergency reflection/Cartesian H repair is not the new construction algorithm or proof of complete geometry |
| [`domain/force_field_naming.py`](../../src/dvbfixer/domain/force_field_naming.py), `force_field_naming.py`, `ffutils/variants.py` | Canonical variant/name and chemistry-state handling | Do not create a second AMBER/CHARMM alias implementation |
| `ffutils/{dat,ligand_valence}.py`, `domain/parameterization.py`, `structure_input.py` | Generated provenance, ligand chemistry knowledge, separate parameterization policy and CIF boundary | No hand-written `.dat` JSON, duplicated ligand rules or new ad-hoc CIF parser |

The source inventory and replacement obligations are already documented in
[PDBFixer usage/scope](../research/pdbfixer-usage-and-replacement-scope.md).
Its audited snapshot has11 constructors/nine seeded-rebuild sites, plus discovery,
mutation, state-carrier and readiness consumers. These are historical source
counts, NOT a fresh inventory made for this handoff. Refresh the existing scanner
when editing consumers; do not rediscover the entire research history first.

## 4. Preserved scientific findings and remaining gates

- Protein prototypes can preserve observations and construct useful constrained
  candidates. Their narrow geometry successes do not prove broad accuracy or
  chemistry coverage. On new inputs, library priors/means/ref2015 did not provide
  a reliable general ranking improvement; do not adopt them as established winners.
- Existing coarse clash gates are not a calibrated universal steric policy:
  [retained native 1–4 controls](../research/protein-completion-unfiltered.md)
  exposed false rejections. Reuse measurement/identity machinery, but version and
  independently qualify topology-aware contact rules; do not silently loosen old
  cutoffs or assume every old accepted/rejected geometry label is chemical truth.
- Full legacy comparisons and isolated downstream experiments show that structure
  defects can arise during H addition/relaxation, not only PDBFixer heavy repair.
  Removing PDBFixer alone is NOT a complete solution.
- [Compatible-noop post-H control](../research/post-hydrogen-local-noop.md): both
  saved states passed offline proposal audits, but **0/2 projected paths passed
  native all-node geometry**; HA286 became incompatible again. Transient negative
  Cα nodes occurred; final States had zero detected D-Cα. Normal C-H length and
  zero final D-Cα were insufficient. Preserve every refusal, bad node and original
  numerical envelope; no post-hoc reflection or threshold widening.
- [Synthetic OpenMM reproducer](../research/openmm-cpu-sign-reproducer.md): first
  oversized series negative; separately frozen representable-force trigger showed
  a reporter/objective gradient inconsistency with11 passing controls. This is
  not direct internal-fallback/binary attestation or proven cause of HA286.
- [Upstream readiness](../research/openmm-upstream-report-readiness.json): compact
  native entry subsequently verified once; issue remains UNFILED, requiring the
  user's own opening/review under OpenMM policy. This side task must not become
  the whole reconstruction project. No automatic maintainer replies or dependency
  patch. Existing scientific counts and later packaging counts stay separate.
- [Historical handoff](pdbfixer-reconstruction-handoff.md) is the chronology and
  evidence index, not the active instruction to create another research branch.
- Installed PyRosetta access is **research-only**. Original source/version/license
  permissions and explicit production approval remain mandatory before production
  integration/distribution of that route. Do not bundle tables/raw empirical
  arrays. Missing original tables do NOT block already authorized local research
  or table-independent contract/geometry development.

## 5. Target architecture — proposed, not implemented

```text
source + exact identity + explicit chemical authority
                  |
        graph/state/ownership request
                  |
      capability admission and explicit routing
                  |
   +--------------+----------------+----------------+
   | protein      | nonprotein     | H geometry     | further strategies
   | construction | graph/closure  | placement      | nucleotide/glycan/metal
   +--------------+----------------+----------------+
                  |
       shared geometry/constraint primitives
                  |
    independent chemistry/stereo/geometry audit
                  |
       source-preserving result and provenance
                  |
   separate parameterization / optional refinement
                  |
       stage/serialization/publication audits
```

### Shared contract requirements

- Complete intended graph and external links, including bond order/aromaticity,
  formal charge, explicit H/state and stereo constraints with authority provenance.
  Chemistry must not be guessed from a residue name, proximity or incomplete atoms.
- Exact source binding, explicit coordinate units, atom identity and separate sets
  for observed, requested-generated, temporarily materialized and explicitly mobile
  atoms. No raw topology indices across rebuilds. No silent promotion of temporary
  FF atoms to output or `.dat`.
- Constraints can express lengths/angles/planarity, specified tetrahedral centres,
  torsional freedom, ring/fragment closure and environment exclusions. L is a
  canonical-protein requirement, NOT a universal stereochemical label; ligand,
  sugar, nucleotide and intentionally non-L chemistry follow their authority.
- Fixed observations remain fixed. Inconsistent observations produce a retained
  invalid-input/ambiguity/refusal result, not an observed-atom reflection or a
  concealed restore after an optimizer moved them. Existing repair-enabled
  workflows require separately explicit movement masks and provenance.
- Distinguish exact source-record preservation from explicitly bounded native
  precision transport. Bind before/raw/returned coordinates and movement masks;
  allowed device rounding is not an intentional geometry edit, and restoring
  moved observations afterward cannot manufacture an observation-preserving run.
  Declare numerical/serialization bounds before execution, never after outcomes.
- Explicit operation-specific capabilities and statuses: unsupported, ambiguous,
  invalid source, no feasible geometry, exhausted search/numerics, unchanged and
  successful reconstruction cannot be merged into one fallback/"clean" state.
- Admission, generation, hard validation, ranking and refinement are separate.
  Reuse full-complex context; candidate scores cannot override stereo/identity
  failure. Preserve all candidates/refusals and bounded-search metadata.
- Version new graph contracts/adapter policies. Keep old `CompletionRequest`,
  Class A contracts, evidence kinds and replay semantics intact behind adapters.

WP0 uses the private `chemical_reconstruction` namespace, as specified in the
[shared-contract decision](chemical-reconstruction-contract-v1.md). It reuses
domain/nonprotein graph concepts rather than inventing a second ligand authority
or renaming the old residue contract "universal". This is a planning boundary,
NOT an implemented generic coordinate engine or publicly registered capability.

### Hydrogen requirements are a parallel workstream, not a final afterthought

Resolve protonation/tautomer/microspecies through existing chemical authorities
and PROPKA/Reduce/variant owners; geometry placement must not silently change the
chemical state or pH-adjust authoritative ligand SMILES. Build H using specified
sp2/sp3/amide geometry and correct atom counts/stereo. Search OH/methyl and other
admitted orientations in geometry-preserving degrees of freedom against the
retained complex. Observed H ownership and explicit re-protonation/removal are
distinct from "new H". Jointly check heavy/H tetrahedral geometry, not just Cα
heavy-volume sign or C-H distances. This is a requirement, not a qualified solver.

Cartesian minimization with finite penalty walls is not a mathematical guarantee
of stereo preservation. Future refinement must either preserve the admitted
geometric constraints by its parameterization or reject invalid returned outputs.
Do not silently invent new native forces, freeze production to Reference, remove
constraints, or assert the OpenMM issue is fixed. Validate after each public
materialization/refinement boundary and again after PDB rounding/publication.

## 6. Capability expansion and integration gates

| Area | Required development / acceptance before claiming support |
|---|---|
| Canonical proteins | All20 residues, complete and partial sidechains, multi-χ, THR/ILE centres, PRO/aromatic rings, disulfides and external anchors; no arbitrary one/two-atom limit |
| Backbone, termini and caps | Explicit peptide closure and true/temporary terminus ownership; OXT/ACE/NME; no fictitious termini at gaps; whole-gap modeling remains separately routed |
| H | Exact state/H count/naming, HA and sidechain stereo, sp2/sp3/amide geometry, permitted orientation search, source-H preservation and downstream validation |
| DNA/RNA | Authoritative nucleotide graph, sugar stereo/pucker, base planarity, phosphate and polymer links; preserving a chain is not rebuilding it |
| Isolated ligands | Reuse Class A authority/identity/publisher; add qualified flexible/closure strategies where required; no silent SMILES matching or state guesses |
| Glycans, PTMs, covalent ligands | Graph spans residue boundaries; anomers, linked anchors and ring closure; explicit Class B qualification, not a Class A fallback |
| Metals/cofactors | Declared coordination/redox authority and suitable strategy or explicit not-assessed/refusal; no generic tetrahedral protein rules |

During transition preserve valid complexes and current public behavior through
explicit adapters/routing. Unsupported *reconstruction* is not permission to drop
a component or claim it was completed. Predeclared fallback to an existing engine
must distinguish lack of capability from scientifically rejected geometry; never
catch arbitrary geometry errors and quietly retry different physics.

Do not remove PDBFixer until discovery, mutation/normalization, state carriers,
every materializing/read-only consumer, package/readiness and broader chemistry
obligations are replaced or explicitly routed and tested. Do not equate selecting
a preparation backend with a PDBFixer-free end-to-end pipeline.

## 7. Work packages and concrete next action

**WP0 — first coding slice; implemented and checked on this SAME branch.**

1. Read this handoff, existing agent research task, protein contracts and Class A
   domain/service. Rebind the existing usage inventory if touching call sites.
2. Write a short versioned shared-contract decision: which graph/authority concepts
   adapt existing domain types, which geometry constraints are new, their units,
   ownership, capabilities, statuses and source/evidence semantics. Proposed types
   must not be advertised as shipped. Do not change old schemas in place.
3. Implement the private pure contract/admission slice and explicit adapters from
   at least one supported protein request AND existing isolated-component graph.
   No coordinate generation, optimizer, network/CCD fetch or public registration
   merely to inspect/admit a request. Both heavy and H operation requirements must
   fit the contract from the start.
4. Tests: exact mixed-complex context and links survive; case/icode/occurrence and
   units stay distinct; graph/state ambiguity and conflicting fixed stereo refuse;
   old protein/Class A evidence readers behave unchanged; no residue-name-only
   graph fabrication; unsupported class cannot become a false success. Pure tests
   use synthetic authorities, not licensed PyRosetta data.
5. Commit the coherent contract/adapter/tests slice here and update this handoff.
   Do not start another native sampling cohort or branch to finish WP0.

**WP1 — shared geometry primitives / first cross-chemistry slice; bounded private
implementation checked.** Adapt tested
internal-coordinate/anchor primitives and a Class A example to the agreed graph
contract; independent validators must measure rather than call the generator.
Close source and rounded geometry before selecting conformers. Existing ideal
lengths/angles are provisional until a documented geometry authority is chosen.

**WP2 — expand protein reconstruction and H in parallel.** Whole/partial sidechains,
multi-χ and rings, then explicit backbone/terminal cases; authoritative geometry
and stereo. Geometry-preserving H construction and orientation solving are an
equal exit condition, not a promise after heavy integration. Keep empirical prior
and physical/context scoring separate from hard validity.
WP2A starts with pinned all-atom CCD authority and ideal roundtrip controls below;
it does not close polymer residue/state, distorted-source, ranking or general H gates.

**WP3 — cross-chemistry and whole-complex qualification.** Freeze new evidence
cohorts/capability strata before execution: protein, isolated nonprotein and linked
chemistry; exact source/candidate/movement accounting. Add nucleotide/glycan/metal
strategies under their own declared gates; do not substitute passage through the
router for successful reconstruction. Retain unsupported/refused cases.

**WP4 — opt-in production adapters, then dependency retirement.** Only after
stereo/H/coverage evidence and explicit approval, integrate consumers one at a
time, preserving variant/link/dat semantics and fallback policy. No default or
dependency change just because WP0/WP1 tests pass.

Maintain objective stop/go criteria before experiments: worthwhile improvement
in stereo/geometry reliability, observed-atom preservation, coverage or cost at
acceptable conformational quality. Keep negative results; do not tune on known
native RMSD, call synthetic coverage general accuracy, or bury side effects.

## 8. Checks, environment and resume discipline

Existing interpreter used in the retained research is the `dvbfixer` scientific
environment. Do not repair/install/swap it merely for this handoff; platform and
resource readiness must be verified for the specific next native protocol. No
permission-denied external directory discovery may be bypassed. Private raw
coordinates/RNG/Systems and licensed tables stay under ignored project paths.

Useful existing focused checks (run applicable tests, not every historical study):

```bash
PYTHONPATH=src:. python -m pytest -q tests/test_protein_completion.py \
  tests/test_protein_completion_source.py tests/test_protein_completion_links.py \
  tests/test_nonprotein_reconstruction.py tests/test_ccd_component_reconstruction.py \
  tests/test_pdbfixer_usage_inventory.py
python scripts/check_agent_docs.py
git diff --check
```

Heavy/H source changes additionally need relevant stereo/hydrogen and seeded-
rebuild regressions before the fast suite. Every dev `minimize`/`zbs` invocation
must include `--no-solvent`; no native runtime settings may be changed solely to
green a test. Last inherited full fast suite:3305 passed,3 optional Torch/Biotite
skips,33 slow deselected — historical unchanged-source result, not new generic-
engine qualification or a fresh suite run in this documentation task.

Continue the WP1/WP2 geometry and H workstream on this same branch. Do not restart completed PDBFixer/Rosetta/OpenMM investigations,
silently retry frozen scientific cohorts, or create per-phase branches. Report
actual test outcomes and update per-work-package status here; historical handoffs
remain evidence, while this document and the user's later instructions own the
forward development direction.

### Documentation completion checklist

- [x] Persistent branch created from the complete current work.
- [x] Scope, reuse map, limitations, architecture and first coding slice written.
- [x] AGENTS/task/historical-handoff discovery updated.
- [x] Local links, source preservation and focused checks verified.
- [x] Validation/quality record created; no pending links.

[Handoff validation/quality record](chemical-reconstruction-handoff-validation.json):
182 focused regressions passed with no skips; agent maps and whitespace checks
pass. The first invocation had170 passes/12 setup errors from a missing basetemp
parent; its JUnit is retained. Only the launch directory was corrected for the
second invocation; no source/scientific threshold/environment change. This is
documentation/regression verification, not new chemistry qualification. No new
native scientific cohort or production implementation was run for this handoff.

## 9. WP0 implementation continuation

The private [contract/admission decision](chemical-reconstruction-contract-v1.md)
now maps to executable DTOs, a pure admission function, independent fixed-constraint
measurement and explicit legacy protein/in-memory Class A adapters. No old APIs,
evidence readers, scientific solver, source parser or production consumers changed.

- All supplied observations and link endpoints remain bound to the request digest.
  Case, insertion code, occurrence, coordinate units and source SHA are distinct.
  Protein links without authoritative order remain unresolved instead of guessed.
- Admission distinguishes invalid masks/fixed constraints, ambiguous state/link
  chemistry, unassessed target chemistry and unsupported declared capability.
  Missing/mobile constraints defer explicitly; all readiness/generation flags stay
  false, including on contract admission. No full-source inventory claim.
- H inventory is explicit; new/temporary H cannot be admitted from an unspecified
  H inventory. Heavy, H and repack ownership remain separate. The synthetic
  12-missing-atom control tests contract breadth, not whole-sidechain construction.
- The first Class A compatibility adapter is intentionally the connected CHNO
  in-memory subset, not all legacy Class A chemistry. Non-CHNO organic graphs
  refuse at this adapter only. Generic DTOs/capability descriptors are not limited
  to CHNO, protein or one/two missing atoms. Extract a shared Class A classification
  policy before expanding this adapter; do not duplicate the old solver's rules.
- Pure-boundary tests guard imports and execution against scientific toolkit
  loading, data-file reads, subprocesses and network. Standard Python source
  discovery is permitted during imports only, not during admission/adaptation.

[WP0 validation record](chemical-reconstruction-wp0-validation.json): 61 new
synthetic controls; 335 final focused tests passed, including unchanged protein,
Class A, CCD, usage-inventory and evidence readers. Full fast run: 3366 passed,
three existing optional Torch/Biotite skips, 33 slow deselected. The final small
follow-up preserving Class A policy values explicitly in `Origin.settings` was
checked by the 335-test focused run and static checks, not another full-suite run.
Ruff passes for all source and the new tests; strict mypy passes for all five
new package modules. The broader existing mypy command reports 41 errors in 14
files, reproduced with byte-identical diagnostics on an unmodified `21a7162`
source archive. Those unrelated failures were neither fixed nor suppressed.

The first full invocation retained 3353 passes/six failures/three optional skips:
the agent omitted the selected environment's bin directory from PATH, so six
unchanged subprocess tests could not start `dvbfixer`. The corrected command only
added that existing bin directory to its child PATH; no package installation,
environment patch, threshold change or test skip. Both original and corrected
reports remain under the narrowly ignored `tmp/chemical-reconstruction-wp0-v1/`.
No new native reconstruction research cohort, production consumer or licensed
data was added. The historical handoff validation JSON remains unchanged.

WP1 starting decision (now implemented below): choose a documented geometry authority and adapt the existing protein
internal-coordinate and Class A construction primitives through the private graph
contract with independent raw/rounded audits. The current Cartesian measurement
module is not a constructor, full chemical validator, CIP implementation or
calibrated steric policy. Do not expose a generic CLI/GUI/default or reinterpret
these synthetic controls as native stereochemical/H qualification.

## 10. WP1 geometry continuation

The [geometry decision](chemical-reconstruction-geometry-v1.md) uses the selected
state's explicitly supplied ideal graph/provenance/units as the authority for
this bounded slice. This is data-driven geometry transport, not a calibrated
all20 geometry library. Tests supply labelled synthetic authorities, never held-out
native positions or licensed rotamer data. Real-chemistry data/qualification gates
remain open.

- `construction.propose` reuses `protein_completion.geometry.extend` and
  `two_angle_tip` through explicitly ordered plans, and the existing Class A
  `_fit_coordinates` rigid-fit owner through a separate lazy adapter. There is no
  coordinate optimizer, ranker, emergency reflection or engine fallback.
- Arbitrary admitted sequential missing subsets fit the plan: the synthetic
  12-atom chain now exercises construction, not merely WP0 mask admission. A
  separate explicit-H smoke uses the same authority; it is not general H chemical
  count/protonation/geometry qualification.
- The Class A route retains its connected CHNO, isolated, in-memory envelope,
  requires the original explicit pH metadata without using it to choose a state,
  and refuses any unowned missing graph atom. Temporary/mobile atoms and generated
  external-link endpoints require future explicit strategies and currently refuse.
- `candidate_audit.audit_candidate` measures rather than reconstructs: request/
  plan bindings, exact generated inventory, graph bond/angle authority, every
  declared constraint and severe generated/context separation. The whole shared
  request remains intact around the target-only rigid fit. Unknown context remains
  listed unassessed; no VDW/CIP/global-L/valence/MD capability is inferred.
- Both raw and generated-only PDB-precision-rounded proposals must pass. Observed
  coordinates, original units/order and context links are never rounded or moved.
  Wrong or partial proposals and both failed audits remain in the private result.
  No PDB bytes, workspace artifact, `.dat` or public bundle is written.

[WP1 validation record](chemical-reconstruction-wp1-validation.json): 34 new
synthetic geometry controls; 465 focused regressions passed with no skips, including
WP0, legacy protein/Class A/evidence and existing chirality/seeded-rebuild/H guards.
Strict mypy passes for all nine private package modules; Ruff passes for all source
and new tests. Full fast: 3400 passed, three existing optional Torch/Biotite skips,
33 slow deselected against the same frozen source snapshot. Agent maps, local
links, source/evidence hashes and whitespace checks pass; all four planned WP1
documentation/map files exist, with no pending links. No production source or
existing scientific threshold changed.
WP0's baseline-only 41 legacy mypy errors remain retained and out of scope.

Next development after this slice: independently sourced/documented real-chemistry
geometry authorities and prospective multi-residue/cross-chemistry controls; expand
whole/partial sidechains, closure and geometry-preserving H together under WP2.
Do not call a synthetic chain a realistic sidechain benchmark or enable production
because its hard geometry passes. Prior native post-H/ranking failures and all
license/source/evidence gates remain unchanged.

## 11. WP2A pinned CCD authority and chain compiler

The [protocol](chemical-reconstruction-ccd-v1.md) was committed as `67c99e8`
**before acquiring/inspecting the pinned control CIFs or executing controls**.
An earlier webfetch endpoint probe returned only an unsupported-content-type error,
not coordinates. It is immutable: the private runner
checks its SHA and the post-acquisition source-pin manifest SHA. Do not edit that
protocol to change outcomes; declare a separate version before future experiments.

- Seven unmodified wwPDB CCD source CIFs and per-file pins are tracked below
  `tests/fixtures/chemical_reconstruction/ccd/`. The existing CCD downloader/parser/
  local pin checker are reused, not a second CIF reader or runtime network fallback.
  Fixture provenance cites official CCD and CC0 usage-policy pages. PyRosetta/
  Dunbrack permissions and public/production gates remain unchanged.
- `ccd_to_all_atom_graph` is a data-conversion helper alongside the unchanged
  heavy-only converter, not a public reconstruction workflow. All source H,
  leaving atoms, explicit bonds/charges and ideal positions are retained. Free
  amino acids keep OXT/HXT/H2; **these are not peptide-residue state authorities**.
- The private `ccd_authority.load_geometry_authority` requires an actual SHA pin
  even at runtime, then sanitizes a temporary explicit-H RDKit graph. Charge changes
  or implicit-H additions during RDKit cleanup, unsupported radicals, unrepresented
  bond stereo and CCD-versus-3D CIP contradictions refuse. There is no state/pH
  selection, AddHs, experimental-coordinate import or silent source repair.
- CIP agreement is established before deriving ordered stereo constraints. Full-H
  controls also receive four-ligand and sp2/aromatic plane checks. The source graph
  remains unchanged; RDKit version `2025.09.6` is retained in evidence.
- `plan_compiler.compile_chain_plan` chooses ordered chain references from graph
  adjacency, source ideal nondegeneracy and the observed mask, not from deleted
  experimental coordinates or conformer scores. It does not change frames to repair
  invalid observations and does not implement a new cone/planar/closure solver.

All **28 predeclared entries** executed: seven components × heavy/H × two proper
rigid transforms. **24 passed both raw and rounded declared-geometry audits**;
four expected compiler refusals remain: EOH heavy-O deletion has fewer than three
observed anchors, and ACT's terminal O has no supported chain frame. All 14 H
entries (10 chiral, four achiral) passed independent raw/rounded CIP readback. Every observation inventory/
coordinate tuple remained unchanged. Request/plan JSON hashes were independently
recomputed; raw proposals and failures remain in the project, not system `/tmp`.

These are **same-CCD-authority ideal roundtrips**, not experimental holdouts,
independent conformational predictions or all20/protein-polymer/H qualification.
PHE's ring passes only for the declared ideal frames; no distorted ring closure
claim follows. The H arm uses the CCD heavy observations directly, not heavy-arm
generated atoms silently promoted to observations. No PDB bytes, `.dat` or public
bundle is emitted. A caller-supplied ideal graph remains a geometry authority,
not a calibrated context-dependent protein geometry library.

After the first formal run, nonnumerical hardening added strict invalid-pin refusal
and refusal of RDKit source-charge cleanup. A labelled deterministic regression
replay produced **all 29 JSON files byte-identical** to the retained first run;
it is not additional independent evidence or another sampling cohort. Original
reports are never overwritten. Tests use temporary mutated copies for negative
source/charge/stereo controls, not edits to tracked inputs or wider thresholds.

Next step: explicit polymer/variant/link/H state authority and prospective observed-
complex controls, then planned planar/closure and conformer/orientation expansion.
Do not simply drop every CCD leaving atom to make a peptide, or apply free-amino-
acid H counts to an internal residue. Reuse existing variant/state/identity owners;
complete heavy and H geometry together without weakening source preservation.

[WP2A validation](chemical-reconstruction-ccd-validation.json): 29 new regression
tests; 495 focused passes and 3429 full-fast passes, three existing optional Torch/
Biotite skips and 33 slow deselected. Strict mypy passes for all 11 private modules;
Ruff passes for all source and the new script/tests. The first full run retained
3427 passes/one fixture-inventory failure/three skips: the inventory recognized only
PDB/FASTA. It now explicitly includes CIF plus the CCD source-manifest allowlist,
retaining exact set equality, duplicate detection and all 63 checksums. Original
upstream CIF padding is preserved through a narrow `.gitattributes` rule, not by
changing source bytes or pins. Existing scientific tests/thresholds, production
paths, environment and prior failure/license gates are unchanged. WP0's inherited
41 legacy mypy errors remain documented, not suppressed or relabelled as passes.

## 12. WP2B conditional peptide chemistry and observed-source probes

[Protocol](chemical-reconstruction-peptide-v1.md) was frozen as `3b19d8d` before
projection or probe execution. It is not edited after outcomes. Existing source
CCDs and the pinned Amber19SB RTP parser/inventory are reused; partial charges
are never converted into formal charges. Canonical naming maps come from the
existing domain owner, not another variant/alias table.

`peptide_state.assemble_witness` applies exact declared C/N substitutions and atom
removals, checks leaving-branch ownership, consumed ports and connectedness, and
proves the joined valence/CIP with explicit chemical extra bonds. Cross-unit
geometry/ideal bond lengths are not invented. Source frames remain independent.
`derive_local_peptide` uses two virtual neutral ALA partners; they are **chemical
witnesses, not actual observed neighbours**, and never become request observations,
generated atoms or output. Parent graphs, removals, source/state inventory and the
complete proof are retained. The four accepted projected inventories have a peptide
N–H count, but its geometry is still unqualified: the H operation and target measured
H refuse explicitly. There is no pH-based state choice or silent LYS→LYN switch.

`observed_peptide` reuses the existing whole-PDB atom/link parsers and peptide
continuity owner. It retains every source chain, heterogen and water, original
source SHA, exact identity and the explicit withhold mask. Only retained observation
DTOs—not withheld experimental coordinates—reach the constructor. Target CB uses
the existing two-angle cone against CA/N/C via a cyclically reordered, CIP-proven
stereo frame; the remaining dependency plan reuses the chain compiler. Carbonyl
phase cannot silently determine CB handedness. Old chain-only defaults and the
frozen CCD roundtrip profile remain unchanged. No new planar/closure solver exists.

### Actual outcomes, including incorrect pre-run expectations

All **12 declared probes** completed. Chemistry: ALA, THR, **LYS** and PHE passed
the conditional joined proof and inventory; ILE and LYN refused.

- The protocol's LYS/LYS refusal prediction was wrong. The pinned CCD LYS is
  already **+1 charged**, not neutral, and its retained inventory matches RTP LYS.
  No charge/H correction or state substitution was made. This is an unexpected
  valid proof, not justification to rewrite the frozen hypothesis.
- ILE unexpectedly failed the fixed canonical inverse-name policy: the comparison
  lacks CCD `CD1/HD11/HD12/HD13` and has RTP `CD/HD1/HD2/HD3`. This is a naming/
  inventory boundary refusal, not evidence of impossible ILE chemistry. No
  opportunistic alias fallback was added. A future qualified naming policy must
  preserve this result and declare its source/name mapping explicitly.
- LYS/LYN refused unsupported explicit variant projection as declared. The +1 CCD
  is not silently deprotonated to satisfy a neutral template.

Observed heavy probes produced **zero coordinate proposals**: 1UBQ A/PHE45 retained
all context and refused partial occupancy (660 source atoms, 653 retained after
seven explicit withholds); 1FR2's selected A/THR11 refused dangling/empty CONECT;
1A3N's selected A/ALA5 refused ambiguous endpoints in the existing declared-link
parser (eight source altloc atoms, four LINK/SSBOND records). These are input/
admission refusals, not failed or passing native geometry trials. All three H arms
gave the intended amide-H-geometry refusal. No context was cropped, heme stripped,
source repaired or tolerance widened. The source files remain byte-identical.

Original evidence is under `tmp/chemical-reconstruction-peptide-v1/probes-01/`.
A separately labelled diagnostic replay adds parent/inventory and admission
payloads; its summary, dispositions and authority digests are identical, and it
is not independent evidence. Synthetic transport tests—not observed structures—
exercise the new CB cone, three-atom THR completion, context retention and source
guards. Those must not be reported as successful observed-complex reconstruction.

### Typing and remaining work

The [WP2B validation record](chemical-reconstruction-peptide-validation.json)
binds the frozen protocol, final source hashes and retained reports: **513 focused
passes; 3448 fast passes, three optional Torch/Biotite skips, 33 slow deselected**.
All 19 new regressions pass. Ruff passes; no observed coordinates were generated.

The private package's strict scoped command is now
`mypy --strict --follow-imports=silent src/dvbfixer/chemical_reconstruction`:
13 modules pass without new ignores/config suppression. The unsilenced strict
command reports **71 errors in four unchanged legacy files** reached through the
reused PDB/continuity adapters. The exact 71 error lines reproduce on the unmodified
`21a7162` source archive with the old sequence-evidence entry point; logs remain
retained. This is separate from WP0's 41-error broader non-strict baseline command,
not a claim that repository-wide typing passes.

Next: qualified explicit residue-name/H alias transport, independently specified
source admission/preparation (preserving originals/context), and amide-H geometry
with external anchors. Do not rerun/repair these frozen observed sources until a
separate prospective policy is declared. Actual neighbour chemistry, full polymer
state/CIP, H geometry, distorted closure and real-complex reconstruction remain
unqualified; production/default/dependency changes remain disabled.

## 13. WP2C explicit inventory naming transport

[Protocol](chemical-reconstruction-naming-v1.md) was frozen as `340d49b` before
the new six-control execution. It is a separate prospective naming policy, not
a repair or relabelling of WP2B's ILE refusal. The old protocol, runner, tests,
CCDs, RTP and canonical naming owner are byte-identical to `7802240`.

The private `inventory_naming.transport_inventory` reuses the domain
`atom_name_policy` with an explicit `AMBER19SB` / `STANDARD` selection. No alias
table was added or edited. It records the raw inventory, complete simultaneous
mapping/rule IDs, normalized inventory, exact source pin and policy selection.
It refuses already-aliased input, implicit-identity collisions, malformed or
unknown local tokens, mutable external rows and unsupported dialect/profile.
The transport DTO verifies that its stored inventories/map agree with the owner
policy, including the source-pin binding. Naming does not choose a chemical state.

External row order and repetitions survive; `-C`/`+N` signs are preserved. Only
external backbone C/N names are qualified here: neighbour residue chemistry is
unknown, so the target residue's sidechain naming rules must NEVER be applied to
an external sidechain atom. This is an explicit refusal, not a reason to discard
the reference. No source PDB, observation identity or generated coordinate is
renamed by this inventory adapter.

### Actual outcomes and limits

All six controls executed. ALA, THR, **ILE**, LYS and PHE passed the transported
exact atom/bond inventory plus existing conditional peptide witness proof. ILE
uses the existing canonical owner for `CD→CD1`, `HD1/2/3→HD11/12/13` and
`HG11→HG13`; no graph search or post-result fallback was used. Renamed atom
counts were 0/0/5/4/1 respectively. LYS/LYN still refused
`explicit-variant-projection-unqualified`; no +1→neutral charge/H edit occurred.
This is not a new formal-charge, bond-order or stereospecific H-coordinate
authority. Equivalent-H naming is deterministic convention, not an independent
pro-R/pro-S geometry qualification.

Original evidence is in `tmp/chemical-reconstruction-naming-v1/controls-01/`.
A labelled regression replay after name-shape hardening preserved all seven JSON
files byte-for-byte and is not independent evidence. No observed WP2B input was
repaired or rerun as a scientific trial. No coordinate constructor ran.

The 36 new regression cases and focused integrations pass (**549 passed**).
The final fast suite passed **3484 tests**, with three optional Torch/Biotite
skips and 33 slow tests deselected; no failures or errors.
Ruff passes. Scoped strict mypy passes 14 private modules; the unsilenced command
still reports the same 71 legacy error lines as the unchanged `21a7162` archive.
No error was hidden with a type ignore or config change.
The [WP2C validation record](chemical-reconstruction-naming-validation.json)
binds the pinned inputs, exact outcomes, final code and retained reports.

Next independent work items remain prospectively specified source admission/
preparation and external-anchor amide-H geometry. Naming transport is now a
reusable boundary, but actual neighbour chemistry, full polymer state/CIP,
observed reconstruction, H geometry and general complex qualification remain
open. Public/default/dependency and data-license gates are unchanged.

## 14. WP2D explicit geometry metrics and external-anchor amide H

[Protocol](chemical-reconstruction-amide-v1.md) was frozen as `8fa8cd9` before
new construction/control execution. Planning had inspected the three pinned
ff19SB parameter rows, explicitly disclosed in that protocol. No new source was
downloaded and no PyRosetta data accessed.

`metric_geometry.MetricGeometryPlan` is a separate private plan type, with explicit
provenance-bound bond/angle metrics involving generated atoms only. It does not
replace the original template geometry or modify CCD chemistry/coordinates.
Duplicate/reversed metrics, observed-only overrides, missing connectivity and
incomplete planar authority refuse. Its new digest binds metric values and
provenance; old `GeometryPlan` fields/digests stay unchanged. The first metric
placement is a planar exterior equal-stiffness angular compromise from three
observed anchors. One anchor may be across an explicit covalent connection;
unknown/absent linkage authority is not guessed from proximity. Other metric
placement families are unqualified, not silently routed to template defaults.

`amide_authority` selects three unique exact rows from the pinned existing
`ffbonded.itp`: H-N length 0.101 nm, C-N-H 120 degrees and XC-N-H 118.04 degrees.
The two angular stiffnesses are equal (418.4). Full-file and exact selected-token
digests bind the source and units; wrong type/function, changed selection, absent/
duplicate rows, unequal stiffness or pin mismatch refuse. The RTP must explicitly
identify N/H/CA as N/H/XC. This is a narrow parameter adapter, not general wildcard
force-field typing, protonation or a calibrated experimental geometry library.

The constructor uses the actual observed neighbour plane and the declared
analytical angular compromise. The measurement-only auditor independently checks
every explicit metric, including cross-component angles, plus retained template
metrics, stereo/planarity constraints and context clashes. Explicit N-H/CA-N-H
metrics replace the incompatible free-CCD H geometry; no inter-template external
ideal frame or bond length is manufactured. Raw failures and generated-only
PDB-rounded audits survive. No observation is moved, optimizer called or second
engine selected. No public API/CLI/GUI/default backend changed.

### Actual outcomes and evidence boundaries

Six synthetic controls executed: ALA, THR, ILE, LYS and PHE passed both raw and
rounded geometry; ALA with incoming angle 100 degrees was rejected in both.
The positive anchor angle 121.96 degrees is intentionally the exact complement
of the two parameter equilibrium angles: these are **same-parameter synthetic
consistency controls**, not independent experimental validation. Positive raw
metric residuals are numerical zero; largest rounded length/angle deviations are
about 0.00061 A / 0.0168 degrees. The distorted case retains 10.98-degree raw
residuals on both angles against the fixed 5-degree tolerance. No source repair,
tolerance change, anchor movement or coordinate ranking was used.

Original evidence is in `tmp/chemical-reconstruction-amide-v1/controls-01/`.
Post-control hardening binds exact parameter-row tokens, rejects a plain plan
trying to use metric placement without metric authority, and requires all three
anchors to be actual observations rather than merely referenced link metadata. Its labelled regression
replay preserved all seven JSON records byte-for-byte. Additional old CCD,
peptide and naming replays preserved all 29/13/7 prior JSON files byte-for-byte,
including old defaults/digests, WP2B ILE refusal and all H refusals. Replays are
regression checks, not independent scientific evidence.

All **31 new regression cases** pass; final focused integrations passed **580 tests**.
The earlier 579-case focused and 3514-pass fast runs are retained but superseded
by the final observed-anchor gate and its extra test; they are not labelled as
final-source verification.
The final-source fast suite passed **3515 tests**, with three optional
Torch/Biotite skips and 33 slow tests deselected; no failures or errors.
They include proper rigid-frame equivariance, a deliberately poisoned free-CCD H
coordinate (no effect on output), audit corruption, external-link/metric/plane
gates and a retained opaque-context clash. One initial test fixture incorrectly
attempted a coordination record with covalent order and was rejected by the
existing contract before the intended assertion; the fixture now uses the wrong
covalent endpoint. The shared connection guard was not weakened. Ruff passes;
scoped strict mypy passes 17 private modules, while the unsilenced strict run
retains the exact same 71 legacy diagnostic lines as baseline `21a7162`.
The [WP2D validation record](chemical-reconstruction-amide-validation.json)
binds the source/protocol/code/report hashes, exact outcomes and qualification
limits; CLI reference and agent map checks pass with explicit source-path isolation.

No observed PDB source was repaired/rerun, and the existing observed adapter still
refuses H operations. This is a reusable metric boundary plus a first planar-H
primitive, **not** full H placement or a one-atom product definition. Measured H
transport, stereospecific methylene/methyl H geometry, arbitrary missing subsets,
actual neighbour chemistry, full-polymer state and real retained-complex H
qualification remain open. Source admission/preparation is the next separately
declared slice; preserve original full context and the frozen WP2B refusals.

## 15. WP2E source-bound observation preparation

[Protocol](chemical-reconstruction-source-v1.md) was frozen as `0d83810` before
the three new source controls. It explicitly declares metadata preparation and
conservative opaque fractional occupancy, rather than repairing/rerunning WP2B
under its old policy. Original fixtures, FF files and old protocols stay exact.

`source_preparation.SourcePreparation` retains original/prepared ASCII/LF text,
both hashes and exact one-based removed-record evidence. Its constructor recomputes
the projection: only whole dangling/empty CONECT records can disappear. Valid
records, ATOM/HETATM/ANISOU, coordinates, occupancy, names/order, headers and
linkage metadata otherwise remain byte-identical. Malformed/self CONECT, altloc
or multiple-model ambiguity refuse, rather than being sanitized opportunistically.
The library accepts bytes and never overwrites a source path.

`PreparedContextRequest` is a separate digest-tagged private contract; the original
request fields, digests and occupancy refusal remain unchanged. Its explicit policy
binds prepared-source hash, preparation digest, retained-observation digest and
the exact fractional set. Only unselected unresolved UNKNOWN components qualify;
fractional targets, resolved chemistry, owned/mobile atoms, constraint atoms and
connection endpoints refuse. Target occupancy is checked BEFORE withholding.
Fractional context coordinates/occupancies remain unchanged and fully participate
in conservative clash checks: they are not normalized, moved or probabilistically
discounted. No altloc exemption or observed-H capability was added.

`audit_source_transport` independently reparses the prepared source and checks the
exact ordered retained observation DTOs, counts, mask scope and origin/evidence
bindings before compilation/construction. A rehashed but source-inconsistent DTO
still fails this audit. The full original/prepared payloads and withheld reference
coordinates do not enter the coordinate constructor. Existing admission, graph
compiler, canonical naming, peptide proof, proposal and raw/rounded audits are reused.

### Actual real-source outcomes, not broad qualification

All **three declared controls** executed; preparation completed for two, requests
and constructors executed for two, and both raw/rounded geometry audits passed:

- **1UBQ A/PHE45:** seven sidechain heavy atoms proposed. Original and prepared
  source bytes are identical; all 660 source atoms remain except the seven explicit
  in-memory withholds (653 observations). All **57** fractional opaque-context
  observations retain their original occupancy and coordinates; no metadata changed.
- **1FR2 A/THR11:** three sidechain heavy atoms proposed, 1686 observations from
  1689 source atoms. Exactly **nine dangling CONECT records** were dropped as whole
  records; their original bytes and line numbers remain in evidence. Every structural
  record and every other metadata line is unchanged. No chemistry/bond was invented.
- **1A3N:** original full source retained, refused
  `explicit-altloc-selection-required`. No prepared file, request or constructor
  exists for that entry. No occupancy winner, alternate-atom deletion or heme strip.

These are explicit observed-sidechain masks and fixed predeclared geometry checks,
**not native-conformer accuracy**, template superiority, full-source chemical
assessment, parameterization or MD readiness. No held-out RMSD scoring/ranking,
geometry-bound adjustment, alternative engine or coordinate repair was performed.
No PDB candidate, `.dat` or public bundle was written; retained `prepared.pdb`
files are source metadata projections only. All source-coverage/MD/public flags
remain false, and unresolved retained context remains visibly unassessed.

Original evidence: `tmp/chemical-reconstruction-source-v1/controls-01/`.
Post-control hardening adds observation-digest binding and independent transport
audit. Its labelled `binding-replay-02/` has an identical summary, all five retained
source PDBs and all raw/rounded additions, but request/plan digests intentionally
change with the stronger binding; **the full evidence JSON is not byte-identical**.
Independent saved JSON/source readback re-audited both candidates in raw/rounded
form without calling the proposal constructor, and verified exact source changes,
observation retention and every request/plan/source digest. Replays/readback are
regressions, not additional independent scientific controls.

### Shared helper extraction and checks

The first adapter imported the existing `renumber.update_conect` owner. Static
mypy traversal then reached 795 legacy errors in 51 CLI-dependent files; all 795
error lines exactly reproduced on unchanged `21a7162` with the same legacy entry
points. This was not a private-package typing failure, but unnecessary coupling.
The existing helper was moved, **not reimplemented**, into `pdbutils.io`, with an
identical executable-body/docstring AST and a typed signature. `renumber.update_conect`
remains the same callable via import alias; `pdbutils` re-exports it too. A clean
subprocess verifies source preparation does not import the renumber command module.

Final scoped strict mypy passes **19 files** (18 private modules plus the extracted
pure I/O owner). Unsilenced checking is back to the same 71 diagnostic lines in
four untouched legacy files; both the initial 795-error and final 71-error logs
are retained, not suppressed or labelled passes. Ruff passes. All **23 new
regression cases** pass; final focused integrations passed **610 tests**, including
renumber/SEQRES controls. The earlier 609-case focused and 3537-pass fast run are
retained but superseded by extraction plus its import/alias regression.
The final-source fast suite passed **3538 tests**, with three optional Torch/Biotite
skips and 33 slow tests deselected; no failures or errors.
Old CCD/peptide/naming/amide replays preserved all 29/13/7/7 JSON files byte-for-byte,
including WP2B input and H refusals and original request/plan digests.
The [WP2E validation record](chemical-reconstruction-source-validation.json) binds
protocol/source/code/report hashes, observed outcomes, source readback and limits.

Next: prospective broader retained-complex and missing-subset evidence plus explicit
H inventory/geometry transport on actual sources. Full-polymer/actual-neighbour
chemistry, measured-H support, complete H families, distorted ring closure,
qualification and public/default/dependency/data-license gates remain open. Do not
promote two geometry successes to a public reconstruction or whole-complex claim.

## 16. WP2F complete selected-residue H with fixed heavy observations

[Protocol](chemical-reconstruction-hydrogens-v1.md) was frozen as `3b85d5c`
before the twelve entries executed. Its prose incorrectly says five 1UBQ targets;
the explicit table has **four** and twelve total entries. That typo was disclosed
before execution; the frozen file is unchanged, the table followed exactly and
no extra target substituted. Four targets in one source are not four independent folds.

`hydrogen_completion` composes existing constructors for a complete explicit H
inventory, never just the convenient atoms. Heavy observations, all context and
occupancies remain fixed. It reuses source preparation/audit, canonical naming,
conditional peptide chemistry and pinned backbone N-H metrics. Carbon CH/CH2
groups use ideal-name signed cones, terminal C-H3/+1 N-H3 and hydroxyl groups use
one deterministic heavy chain frame, and aromatic CH uses explicit CCD scalar
planarity metrics. All frames are observed-heavy and selected from topology/ideal
authority only; no observed-success frame retry, phase search, pH inference,
rotamer optimization, reflection or heavy-atom repair exists. Unlisted groups,
missing heavy atoms, measured target H/D and partial target occupancy refuse.

`GeneratedMetricGeometryPlan` independently binds stricter generated-atom bond/
angle bounds (0.02 A / 5 degrees) while retaining fixed-heavy bounds (0.10 A /
12 degrees). Both use the same 0.7 A clash limit. H planes use 0.005 A; heavy
planes keep 0.05 A. Old plan types/digests and default authority constraints are
unchanged. Both fixed-heavy stereo frames and full four-ligand frames survive.
RDKit also checks the complete joined witness with actual target heavy + generated
H coordinates. This is conditional target CIP with virtual ALA chemistry, NOT
actual-neighbour or full-polymer chemistry, H-position accuracy or pro-R/pro-S
qualification. The old observed adapter's H refusal remains unchanged; this is a
separate private research route, not CLI/Homology/GUI/public capability.

### Actual outcomes: success and negative evidence remain separate

Twelve declared entries completed. Five nominal synthetic complete-H views
(ALA/THR/ILE/LYS/PHE: 5/7/11/13/9 H) passed raw/rounded geometry and conditional
CIP. The synthetic ALA incoming-angle-100 case generated all five H, retained its
amide-angle geometry rejection, and still passed conditional CIP.

Six observed-source entries, selected before geometry inspection:

| Target | Outcome |
|---|---|
| 1UBQ A/ALA28 | All 5 H, raw/rounded geometry and conditional CIP passed |
| 1UBQ A/ILE3 | All 11 H retained; raw/rounded angle rejection, conditional CIP passed |
| 1UBQ A/LYS6 | All 13 H retained; raw/rounded angle rejection, conditional CIP passed |
| 1UBQ A/PHE45 | Fixed heavy-ring plane failed admission; no H constructor/CIP executed |
| 1FR2 A/THR11 | All 7 H, raw/rounded geometry and conditional CIP passed |
| 1A3N | Original full source retained; explicit altloc-selection refusal before request |

There are **two observed geometry/CIP successes**, two geometry rejections, one
fixed-input refusal and one preparation refusal, not six successful H trials.
Ten total candidates (six synthetic/four observed) were constructed; all ten
passed conditional CIP in raw and rounded forms, but only seven passed geometry.
Nothing was filtered, relabelled, cropped, repaired or loosened to increase that count.

Post-hoc diagnostic measurements identify ILE HA-CA-N and CG2-CB-HB residuals
of about -5.75/-6.72 degrees, and LYS HB2-CB-HB3 / HD2-CD-HD3 residuals of about
-9.73/-5.61 degrees, against the unchanged 5-degree bound. Independent exact-cone
H placement is not adequate for all observed tetrahedral distortions. PHE45's
already-observed ring deviates 0.06216 A from its declared plane versus 0.05 A;
this is not a failed H construction. The earlier WP2E PHE mask rebuilt the ring
instead of treating all its deposited coordinates as fixed, so that success is
not contradicted. No new repair policy is inferred from either result.

An initial unit hypothesis that moving HA alone would force RDKit CIP failure
was wrong: the test retained S with unchanged heavy orientation while geometry
correctly rejected the H. That case is now explicit negative geometry evidence;
a mirrored complete synthetic stereocentre is separately rejected by CIP.
Swapping identical methylene H can likewise retain CIP while failing ordered
name-frame geometry. Do not use CIP alone as H-quality or stereospecific-name proof.
The audit was not weakened or changed to produce an expected result.

Original evidence is under `tmp/chemical-reconstruction-hydrogens-v1/controls-01/`.
All 24 retained files replay byte-for-byte on final source. Saved source/request/
plan/candidate readback independently remeasured 20 raw/rounded geometry audits
and 20 conditional CIP audits **without proposal construction**, retaining every
negative outcome. No experimental H reference, native-H score, phase ranking or
candidate PDB/.dat/public bundle exists. Source/FF bytes and prior evidence remain
unchanged; old CCD/peptide/naming/amide/source replays preserve 29/13/7/7/9 files.

### Verification and unresolved integration behavior

All **27 new regression cases** pass. Final focused fast lane: **634 passed,
three existing slow tests deselected**. The 27 new cases plus both seeded rebuild
slow boundaries passed together (**29 passed**, 14.6 s); renumber's slow boundary
passed separately (one pass). The full fast suite passed **3565 tests**, three
optional Torch/Biotite skips and 33 slow deselected. Ruff passes; scoped strict
mypy passes 20 files (19 private modules plus I/O owner). Unsilenced mypy retains
the same 71 diagnostic lines in four unchanged legacy files, not suppressed.

The large 637-case slow-inclusive focused run was NOT completed after the unit
correction: outer limits of 120 and 600 seconds expired while the seeded prepare
test was displayed. Logs are retained. That legacy test separately passed in
11 seconds and in the 29-case boundary run; the cause of the combined-run stall
is unresolved. Do not relabel either timeout as a pass, attribute causality to
the new H code without evidence, add skips, weaken assertions or change the
production numerical platform. This remains a separate integration investigation.
The [WP2F validation record](chemical-reconstruction-hydrogens-validation.json)
binds protocol/source/report hashes, all positive/negative outcomes, readback and
the unresolved combined-run timeout evidence.

### WP2F current-branch integration closeout

On `9c0705f`, macOS arm64, Python 3.12.13 and pytest 9.1.1, the **637-case
slow-inclusive list passed in one pytest process in 29.85 s**. The previously
last-displayed seeded prepare case took 11.071 s. No pytest workers, per-test
retries, new skips, assertion edits, or numerical platform overrides were used.
The exact historical list from `focused-01.xml` initially failed collection
(two old node names, zero executed). The completed run preserves order with
two current successors: the corrected CIP/geometry negative control and the
inventory test for ten rather than nine rebuild sites. JUnit readback verified
all 637 names in order. This closes the current integration check; it does not
establish why the historical invocations timed out.

The whole Python suite on that revision was also checked in separate lanes:
4,544 fast passes, three optional skips; 32 slow passes, one optional skip.
The two Torch checks and independent Biotite check then passed with pytest
in a temporary environment inheriting the installed sampling runtime. The
water two-stage RESP check passed with the Standard interpreter calling a
fresh separate prefix from `environments/psi4.yml`. JUnit identity comparison
confirmed **4,580 distinct tests passed across environments**. The 637
integration tests overlap this count. Existing SWIG, NumPy binary-size and
MDAnalysis CONECT-to-TER warnings remain visible. These are software
regressions, not scientific qualification of general reconstruction.

Local evidence: `tmp/chemical-reconstruction-hydrogens-v1/integration-closeout-9c0705f/`.
SHA-256 of ordered node list: `4d063ea58b033db33d48c2ae7873069ce50f9e350612ba03b6e6c42f613a6db4`.

| JUnit report under evidence directory | SHA-256 |
|---|---|
| `chemical-reconstruction-combined-637-02/results.xml` | `bc16dfa797f22d81306dabcaaefe1fc68ad6f1fb5c72fe5a683b5e653f0922cd` |
| `chemical-reconstruction-current-fast-01/results.xml` | `75959c92e8c88d066f11d6d201984b085cf507a6fb8f00652a15c8383ffa3d30` |
| `chemical-reconstruction-current-slow-01/results.xml` | `a8b6302458313077b218e42d14329c3c0d9a12970611560d1cdfaf633de69d84` |
| `sampling.xml` | `45b2ccd835b74900733e37928e1da911b32854b898595ace2f7469dd121dd689` |
| `psi4.xml` | `90521c9b6d5af6d5a6ec743e521afb69827f3024e77369d32ec2feef7d6de768` |

Next at WP2F (completed in WP2G below): declare a joint generated-only sp3-group fitting policy to distribute angular
strain instead of independently satisfying two cone angles, preserving current
negative results and the same observation ownership. Fixed-heavy ring defects
require a distinct source policy, not a hidden H workaround. Broader complex/
chemistry evidence, measured/partial H transport, all20 and stereospecific H names,
actual neighbour/polymer chemistry, hydrogen-bond quality and production/default/
dependency/data-license gates remain open.

## WP2G — joint generated-only sp3 H orientation (2026-11-20)

The [frozen joint-H protocol](chemical-reconstruction-joint-h-v1.md) was committed
as `7d8267b` on the persistent branch before numerical execution, with baseline
`8daa3b6`. No branch/worktree, public capability, default replacement, chemistry
change, mask/phase search or relaxed threshold was introduced.

`joint_hydrogen_geometry.py` adds explicit `DirectionGroup` and digest-tagged
`JointMetricGeometryPlan` records. `compile_joint_hydrogens` upgrades only neutral
carbon 3-heavy/1-H and 2-heavy/2-H cone groups. All heavy-neighbour directions
participate equally in one proper rotation, reusing the unchanged
`model.diffusion.geometry.weighted_kabsch` owner on normalized antipodal clouds.
Translation is checked but never applied; observations stay fixed. Each group's
generated H shares that rotation and keeps source lengths/internal H-H angles.
Backbone amide, aromatic CH, hydroxyl and terminal-three-H strategies are unchanged.
The constructor caches one fit per group; the independent candidate auditor checks
authority, complete membership, fixed-heavy ownership and geometry without fitting.

All twelve declared comparison entries executed with the EXACT WP2F requests,
constraints, states, masks, names and fixed/generated audit policies:

- Five nominal synthetic controls passed raw/rounded geometry and conditional CIP.
- Observed 1UBQ ALA28 (5 H), ILE3 (11 H), LYS6 (13 H) and 1FR2 THR11 (7 H) passed
  raw/rounded geometry plus conditional CIP. ILE/LYS improve over the unchanged,
  retained WP2F angular failures; the old algorithm still rejects those inputs.
- Synthetic ALA incoming angle 100 remains geometry-rejected despite CIP pass.
  PHE45 still refuses its fixed-heavy ring plane before construction; 1A3N still
  refuses unresolved altloc. No fixed-heavy source workaround was added.

These are known retrospective cases with a prospectively frozen algorithm, not
independent folds or native-H accuracy evidence. Of six observed declarations,
five produce prepared requests, four run coordinate construction and four pass;
the other two are fixed-input/preparation refusals. Conditional CIP remains
necessary but does not validate H coordinates or stereospecific H naming.

Saved old/new views were decoded independently: request/constraints/policies and
plan bindings match; saved observed originals/prepared bytes were rechecked.
Twenty raw/rounded geometry and twenty conditional-CIP audits match the retained
reports with constructor/fitter calls forbidden. All 113 files across joint,
complete-H, source, amide, naming, peptide and CCD replays are byte-identical.
Readback and replays are regressions, not additional scientific trials.

Verification: 34 new cases; focused fast **668 passed**, three slow deselected;
separate joint/H/seeded/renumber boundary process **67 passed**; full fast
**3599 passed**, three existing optional Torch/Biotite skips, 33 slow deselected.
Ruff passes and scoped strict mypy passes 21 files. Unsilenced mypy exposes 793
legacy diagnostics in 51 files through the reused helper's dependency graph:
the exact diagnostic multiset matches an unchanged `8daa3b6` source archive,
with zero new errors. The helper was not copied/refactored to hide those errors.
CLI/GUI generated checks pass when bound to this checkout (`PYTHONPATH=src:.`).
The old WP2F large combined slow-inclusive timeout is still unresolved, not
closed by this small boundary run. See the
[WP2G validation record](chemical-reconstruction-joint-h-validation.json) for
source/protocol/report hashes and retained evidence paths.

Next at WP2G (bounded extension completed in WP2H below): prospectively declare broader explicit-chemistry/H coverage and independent
quality evidence before extending this algorithm. Keep heavy reconstruction and
H geometry as equal tracks within the shared retained-complex architecture.
Measured/partial H, all20/linked chemistry, actual-neighbour/polymer witnesses,
stereospecific names, native-H/hydrogen-bond quality and broad complex qualification
remain open. Fixed-heavy ring repair requires a separate explicit source policy.
Public/default/dependency replacement and production/data-license approval remain
disabled; local PyRosetta research permission is not production permission.

## WP2H — explicit planar-N and thiol H groups (2026-11-20)

[Protocol](chemical-reconstruction-extended-h-v1.md) frozen as `c6c13b0` before
acquiring eight unmodified RCSB CCD sources (ASN, GLN, ARG, CYS, TRP, GLY, PRO,
HIS). The separate CC0 fixture manifest was pinned in `c3f8c0c` before numerical
controls. The original CCD manifest, force fields, naming owner and all previous
protocols/pins remain unchanged. This is still the same persistent branch.

The separate `compile_extended_hydrogens` entry point admits N-H/two-heavy and
N-H2/one-heavy groups only when their exact parent/neighbour set has the existing
CCD authority's sanitized SP2 planarity proof and supported charge/H bonds. It
also admits neutral single-bond thiol S-H, not thiolate or disulfide chemistry.
Planar N-H reuses metric planar-exterior placement; named N-H2 and S-H use pinned
CCD chain torsions in deterministic observed-heavy frames. N-H2 has an additional
0.005-A complete-group/heavy-anchor plane. The unchanged joint-carbon compiler is
then applied. No numerical engine, phase search, protonation inference, measured-H
replacement, source repair or observed movement was introduced. The explicit origin
policy is `complete-H-groups-v2-explicit-sp2-N-thiol`; old defaults still refuse
the new group chemistries.

All sixteen declared entries executed:

- Six synthetic ASN/GLN/ARG/CYS/TRP/GLY cases passed raw/rounded geometry and
  conditional CIP (6/8/13/5/10/3 H). These are ideal-authority consistency controls,
  not native-H holdout evidence.
- Observed 1UBQ A/ASN25 (6 H), A/GLN2 (8 H), A/GLY10 (3 H), and 1FR2 A/CYS23
  (5 H), A/TRP74 (10 H) passed raw/rounded geometry plus conditional CIP with every
  observation/context record retained under the existing source policy.
- Observed 1UBQ A/ARG42 was refused before coordinate construction: its fixed-heavy
  guanidinium plane deviation is 0.099886509 A against the unchanged 0.05-A bound.
  No target substitution or implicit heavy-geometry correction was attempted.
- Synthetic and observed PRO refuse the existing H2-based peptide substitution
  (`removal outside named source components`). Both HIS entries refuse because
  the exact same-named RTP state is unavailable; no HID/HIE/HIP substitution.

Thus eight observed declarations yield six prepared requests, five constructors,
five raw/rounded geometry/CIP passes, one fixed-input and two chemical-authority
refusals. No all20 or missing-heavy-sidechain support follows from this H slice.
Chemistry still uses virtual neutral-ALA witnesses, not actual-neighbour polymer
chemistry. Conditional CIP still does not establish H-coordinate/pro-R/pro-S quality.

Independent saved readback decoded twelve views, rechecked all eight original/
prepared observed sources, repeated 22 geometry and 22 conditional-CIP audits with
constructor/fitter calls forbidden, and remeasured the ARG fixed-plane refusal.
All 146 files across the new controls and seven old arms replay byte-identically;
these are regression replays, not independent trials.

Verification: 39 new cases; final focused fast **708 passed**, three slow deselected;
split joint/H/seeded/renumber/fixture boundaries **107 passed**; full fast
**3638 passed**, three existing optional Torch/Biotite skips and 33 slow deselected.
Ruff and scoped strict typing pass. Source-bound, nonincremental strict checking
also passes 22 explicitly selected files including the shared geometry/sequence
dependencies. The ambient-import invocation still reproduces the exact 793 legacy
diagnostics: retain the import-context distinction, not a global typing-pass claim.
An initial test expected a nonexistent specific planarity finding code; it now
checks the real constraint-conflict code AND directly measures failure of that
same plane. The fixture test initially lacked the new metadata allowlist entry;
the explicit source manifest was added, without changing checksums/assertions.
Initial failures remain in the [validation record](chemical-reconstruction-extended-h-validation.json).
WP2F's large combined slow timeout remains unresolved.

Next at WP2H (bounded PRO/HIP declarations completed in WP2I below): declare explicit leaving-atom/variant state proofs (not a residue-name guess)
before PRO or histidine can progress; continue toward all20 heavy/H coverage and
full retained-complex sidechain reconstruction. Native-H/name/orientation evidence,
measured/partial H, actual-neighbour/polymer chemistry, linked/ring heavy repair,
broader complex qualification and production/public/default/dependency/license
gates remain separate and open. Do not repair ARG's fixed source or infer a state
merely to increase this protocol's pass count.

## WP2I — declared PRO/HIP states and source-only metrics (2026-11-20)

The [state declaration protocol](chemical-reconstruction-declared-state-v1.md)
was frozen as `19dc275` from `1d52019`. The new private
`PeptideStateDeclaration` binds exact target/state, parent/ALA/inventory digests and
both directed substitutions. `DeclaredPeptideAuthority` subclasses the existing
authority but re-proves its whole projection on construction and uses a separate
tagged digest/provenance. The shared witness assembler, inventory transport,
source adapter, variants owner and independent validators remain canonical.

PRO explicitly removes its CCD-marked leaving N-H, not absent H2. HIP is an
explicit caller-requested state whose name maps to HIS through the existing
`VARIANT_TO_PARENT`; the unchanged +1 CCD HIS graph must exactly match the HIP RTP
inventory after peptide leaving-atom removal. No sidechain atom, formal charge or
bond order is edited. This does NOT establish the native protonation of 1UBQ HIS68
or select a state from pH. Unchanged-graph HID/HIE declarations refuse their exact
inventory mismatch; neutral transformations remain unimplemented.

The H compiler requires a real fixed/unit-occupancy incoming C with an explicit
order-1 peptide bond. PRO uses no fictitious backbone H/type and adds the fixed
N/Cpre/CA/CD plane at the existing 0.05-A bound. HIP reuses exact ff19SB amide
typing. Virtual ALA chemistry never substitutes for real observed neighbours or
enters output; actual-neighbour/polymer heavy-angle qualification is still open.

Two initial PRO integration refusals are retained, not retrospectively passed:

1. `controls-01`: chemistry was proved, but no backbone H meant no amide override
   metrics and the nonempty metric-plan contract refused before construction.
2. Before repeating, [the integration addendum](chemical-reconstruction-declared-state-metrics-v1.md)
   was frozen as `50fb041`, materializing complete source H metrics rather than
   weakening that contract. `controls-02` then hit the old nonplanar-override guard,
   again without constructing any PRO coordinates.
3. Before another run, [the source-only ledger contract](chemical-reconstruction-source-metrics-v1.md)
   was frozen as `96da6bb`. Separate `SourceMetricGeometryPlan` and
   `JointSourceMetricGeometryPlan` now bind complete H bond/angle coverage to the
   exact canonical graph, provenance, protium mask and unchanged numerical source
   values. The auditor checks that equality without generation. Old planar
   override and nonempty guards remain unchanged; arbitrary cone/joint overrides
   remain refused. PRO carries 25 genuine source metrics, not dummy N-H rows.

Final `controls-03` executes the SAME eight declarations with unchanged states,
observations, masks, synthetic anchors and bounds: synthetic PRO (7 H) and HIP
(8 H), observed 1UBQ A/PRO19 (7 H) and A/HIS68 explicitly requested as HIP (8 H)
all pass raw/rounded geometry and conditional CIP. HID/HIE unchanged-graph proofs,
wrong-PRO-H2 and wrong-source-pin remain refused. No state/target substitution,
phase search, heavy repair, optimizer, reflection or tolerance change was used.
These are bounded controls on known cases, not independent folds/native-H quality.

Saved readback decodes all four final views/declarations/source proofs and repeats
eight geometry and eight conditional-CIP audits with coordinate construction and
fitting forbidden. The two observed original/prepared sources match; HIP and all
four chemistry-negative evidence files match BOTH earlier runs byte-for-byte.
PRO input declarations, chemical graphs, observations, masks and typing match both
earlier runs. Final replays across nine arms reproduce all 159 files byte-for-byte,
including the original WP2H PRO/HIS refusals; no repeat is counted as new science.

Verification: 36 new cases; final focused fast **744 passed**, three slow deselected;
split declared/extended/joint/H/seeded/renumber/fixture boundaries **143 passed**.
Full fast **3674 passed**, three existing optional Torch/Biotite skips, 33 slow
deselected. Ruff passes;
scoped strict typing passes 22 selected files and source-bound nonincremental strict
checking passes 23. Ambient-import typing still exposes the exact 793 prior legacy
diagnostics, not suppressed or called a global pass. An initial wrong-kind test
fixture retained covalent order on an UNKNOWN link and correctly failed DTO
construction; its valid unknown-link fixture now tests the compiler's refusal.
See the [validation record](chemical-reconstruction-declared-state-validation.json)
for all source/report/protocol hashes and initial/final outcomes.

Next at WP2I (bounded coverage completed in WP2J below): retain the separation between explicit state selection and graph-changing
microstate transformations. Continue all20 heavy/H and whole-sidechain/closure
work with declared chemistry, not inferred neutral histidines or a PRO-only
product. Measured/partial H, actual-neighbour/polymer evidence, external heavy
angles, native-H/name/orientation quality, broader linked/complex qualification,
the unresolved WP2F combined slow timeout and production/public/default/dependency/
data-license gates remain open.

## WP2J — all20 source coverage, separate heavy/H arms (2026-11-20)

The [all20 protocol](chemical-reconstruction-all20-v1.md) was frozen as `cbb28b4`
from `91ef103`, before acquiring the seven remaining unmodified CC0 CCD sources
(ASP/GLU/LEU/MET/SER/TYR/VAL). Their separate manifest and global fixture inventory/
metadata allowlist were committed as `6c58855` before numerical controls. The
original sources/manifests, FF, naming and variant owners remain unchanged.

The exact declared state table covers twenty canonical SOURCE residue types;
ASP requests ASH, GLU requests GLH, HIS requests HIP. These are explicit experimental
states proved against unchanged CCD graphs, NOT native-state/pH inference or all
default-state coverage. Every row uses the existing declared-state witness,
inventory transport and validators. No new coordinate strategy, ring solver,
rotamer search, phase ranking, source repair or public capability was introduced.

`compile_peptide_request_plan` extracts the old probe helper's existing CB-cone /
chain behavior, avoiding fake source-probe metadata for synthetic requests.
`heldout_scoring.py::score_heavy_holdout` adds exact-identity, complete-mask,
unit-occupancy heavy scoring AFTER proposals: unchanged-frame RMS/max displacement,
no alignment, symmetry relabelling, acceptance gate or constructor input. Reference
coordinates are retained separately; neither request nor compiler accepts them.
Complete geometry-rejected candidates can be scored; incomplete ones cannot.

All **80 declared entries** executed (20 sources x synthetic/observed x heavy/H):

| Arm | Declared | Raw/rounded geometry passes | Other outcomes |
|---|---:|---:|---|
| Synthetic whole-sidechain heavy | 20 | 19 | GLY has no sidechain-heavy atoms: not applicable |
| Synthetic complete H | 20 | 20, also conditional CIP | Same-authority consistency, not native quality |
| Observed whole-sidechain heavy | 20 | 18 | GLY not applicable; no eligible interior MET |
| Observed complete H | 20 | 16, also conditional CIP | Three fixed-plane refusals; no eligible interior MET |

Heavy withholds every canonical sidechain heavy atom, not just one/two atoms;
H keeps all original selected heavy atoms fixed. **These are separate arms, not a
heavy-then-H workflow.** Heavy uses the unchanged WP2E 0.10-A / 12-degree policy;
H uses fixed-heavy 0.10-A / 12-degree and generated 0.02-A / 5-degree bounds.
Do not pool counts as one identically gated scientific success statistic.

Observed H refuses 1UBQ ARG42, explicitly ASH/ASP21 and TYR59 before generation:
fixed-plane deviations 0.099886509 / 0.141325012 / 0.064521902 A exceed the unchanged
0.05-A bound. Heavy reconstruction deliberately removes those sidechains; its
passes do not repair or overturn the fixed-input H refusals. MET1 is present only
at the source terminus, not the required interior target; no later/different file
was substituted. Both synthetic MET arms pass, so this is a selection limitation,
not failed MET chemistry. GLY empty masks are never counted as reconstruction
passes. PHE here is the declared first interior PHE4, NOT historical PHE45; THR is
1UBQ THR7, NOT historical 1FR2 THR11. Previous refusals still replay unchanged.

**Geometry acceptance is not native conformation recovery.** All eighteen complete
observed heavy candidates have raw/rounded exact-name, unsymmetrized holdout
scores. Raw RMSD median is **1.4313 A**, range **0.0867–5.9047 A**; worst is the
ten-heavy TRP74 sidechain in 1FR2, despite its declared-geometry pass. The engine
uses one pinned ideal phase, not complex-aware native conformer selection. Scores
never influenced generation/ranking/acceptance and do not establish superiority
over a baseline. Native-H accuracy remains unmeasured. These source families and
synthetic consistency repetitions are not independent folds.

Independent saved readback verifies 40 original/prepared source pairs, 78 requests,
76 plans, 146 geometry audits, 72 full-H conditional-CIP audits and 74 heavy scores,
with proposal/fitter calls forbidden. It separately remeasures the three fixed
planes and checks native heldout identities/coordinates against saved originals.
All 320 files across ten final replay arms match byte-for-byte, including old WP2H
refusals and WP2I's final control outputs. Earlier WP2I PRO interface failures remain
retained separately, not reclassified. Readbacks and replays are regression checks,
not new scientific trials.

Verification: **38 new cases** pass; focused fast **782 passed**, three slow
deselected; split H/heavy/seeded/renumber/fixture boundaries **181 passed**. Full
fast **3712 passed**, three existing optional Torch/Biotite skips, 33 slow
deselected. Ruff and scoped
strict typing pass 23 selected files; source-bound nonincremental strict checking
passes 24. The ambient invocation retains the exact 793 legacy diagnostics, not
hidden or counted as a global pass. Source fixture integrity is checked with exact
set/checksum equality. See the
[validation record](chemical-reconstruction-all20-validation.json) for hashes,
denominators, native-score evidence and retained refusal details.

Next at WP2J (bounded nonempirical baseline completed in WP2K below): freeze a genuinely complex-aware conformer proposal/ranking policy and its
heldout comparison before changing geometry or claiming native recovery. Keep
full-sidechain and H correctness as equal tracks; their combined lineage/ownership
and independent final audit remain a separate integration gate. No reduced masks,
relabelled native references, permissive clash/plane thresholds or chosen-success
targets to improve the observed table. Broader chemistry, actual-neighbour/polymer
evidence, measured/partial H, native-H/name/orientation quality, the old unresolved
WP2F slow timeout and public/default/dependency/production/license gates stay open.

## WP2K — graph-fragment grid with retained-context ranking (2026-11-20)

[Protocol](chemical-reconstruction-conformer-grid-v1.md) frozen as `802c677` from
`19025c8`; the path-independent
[baseline signature ledger](chemical-reconstruction-conformer-baselines-v1.json)
was committed as `cc43cca` BEFORE new search. It records only WP2J source/state/
mask/status and rounded GENERATED-coordinate hashes, not native coordinates.
The same twenty observed declarations are used; GLY remains N/A and the eligible
interior MET is still absent. All baseline signatures match before any rotation.
No new source, PyRosetta data, empirical prior, native engine or default change.

`torsion_geometry.py` compiles graph-cut axes from the existing sanitized chemical
witness, not residue-specific chi tables. Eligible single nonaromatic/nonconjugated
SP2/SP3 bridges point away from exact observed roots; all moving downstream heavy
atoms must be generated. Cycles, conjugated axes, observed distal anchors, empty
terminal motions and external generated links have explicit exclusion reasons.
PRO ring puckering is not sampled. Whole branches and aromatic/fused rings remain
rigid fragments. The rotator reuses RDKit Get/SetDihedralDeg; source observations
must remain bit-identical after EVERY nonzero operation, never restored afterward.
Scratch witness/H coordinates never enter output or become qualified H geometry.

`conformer_search.py` has a separate digest-bound search plan/strategy. The ordinary
single-proposal constructor explicitly refuses it. Grid offsets are `(0,-120,+120)`
relative to baseline torsions, complete Cartesian products in root/identity order,
at most 256 combinations (no truncation). Index 0 preserves baseline additions
exactly. All attempts retain raw/rounded geometry, all-path torsion trace and steric
score evidence. The measurement-only trace checks every generated-involving local
heavy four-path, including UNSAMPLED central bonds, at raw 1e-6/rounded 0.25 degrees.
These are provenance tolerances, not changed geometry acceptance bounds.

`steric_ranking.py` reuses the existing diagnostic VDW radii. It counts every unique
eligible pair involving a generated atom against the FULL retained context and
other generated atoms, excludes authoritative 1-2/1-3 paths, never downweights opaque
fractional atoms, and refuses missing radii/over-budget contexts rather than cropping.
After unchanged raw+rounded heavy geometry AND trace gating, selection minimizes
rounded sum of squared overlaps, then worst overlap, then index. This is NOT a force
field, calibrated energy/posterior, H-bond/solvation model or new VDW pass threshold.
No reference/RMSD enters construction or ranking. The driver only extracts native
holdouts after search/selection has returned; tests enforce that boundary.

All twenty entries executed: eighteen selected searches, one GLY N/A, one missing
eligible interior MET. Across the eighteen searches all **302** conformations were
constructed, **265** passed the combined raw/rounded geometry+trace gate, **37**
failed geometry, and **zero** failed the all-path trace. No new geometry, clash,
plane or source-preparation threshold was tuned. This is not an all20 native pass rate.

On the SAME known cases, rounded exact-name heavy RMSD median changes from
**1.431404 to 0.530263 A**: nine improved, eight unchanged and **one worsened**.
1FR2 TRP74 improves 5.904726 -> 0.263223 A. The important retained negative is
explicit ASH/1UBQ ASP21: steric-overlap sum improves 1.000021 -> 0.690350 A^2 while
native exact-name RMSD worsens **0.530115 -> 1.535525 A**. It is NOT rescued with
the reference, a new objective term, atom-name swap or another grid. ASH is a
declared experimental state, not inferred native protonation; unsymmetrized RMSD
and steric overlap are separate measures. WP2J already recorded this source's
fixed-plane defect, so RMSD alone is not chemical correctness; the case stays in
the denominator. Old WP2J bad native scores stay intact.
These retrospective source families are not independent folds or broad/native-H
qualification; a nonempirical relative grid is not a Dunbrack library.

Constructor-free saved readback (including SetDihedral disabled) verifies twenty
original/prepared source pairs, all topologies/grids/rounding/baselines/selection,
36 baseline geometry audits, **604** attempt geometry audits, **604** all-path trace
audits, **604** steric-score recomputations and **640** baseline/attempt native-score
measurements. Baseline native scores equal the saved WP2J scores. Every raw/rounded
candidate, including rejected geometry, retains its postselection reference score.
All **381 files** across eleven final replay arms match byte-for-byte. Replays,
readbacks, mathematical controls and repeated native requests are not new trials.

Verification: initial four source-math controls passed before native search; 41
extended tests passed, then an additional strict-grid metadata case brought the
final new set to **42**. Focused fast **824 passed**, three slow deselected; split
H/heavy/grid/seeded/renumber boundaries **223 passed**; full fast **3754 passed**,
three existing optional Torch/Biotite skips, 33 slow deselected. Ruff passes;
scoped strict typing passes 26 selected files and source-bound nonincremental
strict typing passes 27. The ambient-import run retains the same 793 legacy errors.
WP2F's large combined slow timeout remains unresolved, not causally closed here.
See [validation](chemical-reconstruction-conformer-validation.json) for pinned
source/report hashes, per-case comparisons and the negative ASH outcome.

Next: independently qualify additional structures/folds and ranking physics before
inferring broad native recovery. Empirical backbone-conditioned priors, continuous
orientation/refinement and H-bond/electrostatic/solvation terms need separately
declared evidence, not retrospective tuning to remove ASP21. Heavy/H ownership and
lineage integration, measured/partial H, actual-neighbour/polymer/link/metal/ring-
puckering chemistry, native-H/name quality and public/default/dependency/production/
data-license gates remain open. Production PyRosetta/data use still requires the
user's documented original-source/license permissions and explicit approval.

## WP2L first slice — rounded-heavy conditioning contract (2026-11-20)

[Protocol](chemical-reconstruction-heavy-h-v1.md) frozen as `bb292e8` from
`8d01121`; [parent ledger](chemical-reconstruction-heavy-h-parents-v1.json)
committed as `0475f76` BEFORE new staged-H scientific controls. The ledger pins
all twenty saved WP2K artifact hashes and eighteen selected rounded-heavy addition
signatures. GLY N/A and MET's absent eligible interior target remain unchanged.
No parent search was rerun for NEW scientific evidence. Old searches were replayed
only to check regression identity.

`heavy_conditioning.py` adds a distinct `HeavyConditionedRequest`, not a prepared
source subclass. It retains the original request and complete rounded candidate,
with a new tagged snapshot digest/origin. Numeric H inputs contain original
observations plus committed generated-heavy points; the original generated-heavy
mask remains explicitly available in outer provenance, never source-owned.
The DTO rejects nested/foreign source requests, source observation changes (even
numerically equal but digest-distinct scalar transport), wrong/missing/extra heavy
atoms, wrong elements/units/occupancy, non-PDB-rounded coordinates, changed original
chemistry/links/pH/constraint prefix, temporary/mobile atoms, and partial/mixed H
generation masks. Planning mode has EMPTY inner generation and cannot pass ordinary
completion admission; compiled H mode owns exactly the authoritative H mask.

The existing declared-state/extended/joint H compilers preserve this DTO through
`dataclasses.replace`, including PRO's intermediate plane constraint and existing
versioned compiler-origin settings. Those additions are transportable, not independently
qualified merely by the DTO: final staged auditing MUST recompile the declarative
plan and bind all authority/parameter settings before accepting any envelope.
This contract alone proves neither parent selection nor geometry.

The old fractional-scope checks were extracted verbatim into
`contracts.validate_fractional_context`; PreparedContextRequest fields/digests and
behavior stay unchanged. Admission recognizes fractional atoms for conditioning
ONLY through its exact original PreparedContextRequest proof. The shared scope
check still forbids selecting/owning/constraining/linking those opaque atoms.
`audit_source_transport` remains unchanged and rejects conditioning with
`prepared-context-request-required`, rather than certifying generated conditioning
as source observations. Generic HEAVY/HYDROGENS separation is unchanged.

Tests use synthetic inputs and tracked CCD/force-field authorities, not required
ignored parent outputs. Four source-math compile controls exercise SER/THR/PRO/HIP;
they do NOT constitute staged H proposals or scientific continuation of the frozen
parents. See the [conditioning validation record](chemical-reconstruction-heavy-h-conditioning-validation.json)
for tests, replay counts and remaining gates.

Verification: **29 new regression cases**, **115 focused passes**, **32 split
boundary passes**, and **3783 full-fast passes**, three existing optional skips,
33 slow deselected. The first full-fast run failed six CLI subprocess tests because
the absolute Python invocation omitted its environment's `bin` from `PATH`; that
failure is retained, and the complete rerun with corrected `PATH` passed without
code/test/threshold changes. All **381 old-control files** across eleven arms remain
byte-identical. Ruff, agent maps and generated CLI/GUI checks pass. Scoped strict
typing passes 27 files and source-bound nonincremental strict typing passes 28;
the ambient diagnostic multiset remains exactly the same 793 legacy errors.

**Next at the first slice (implemented in the continuation below), on the SAME branch:** implement the bounded strict known-DTO research
decoder; staged heavy→H constructor and separately role-labelled raw/rounded
envelopes; constructor-free lineage/rounding/geometry/CIP/pair-coverage auditor;
synthetic corruption/failure tests. Then execute the frozen twenty-entry continuation
from saved parents without resampling, retain every H refusal, independently read
back evidence and replay old controls. H failure must NOT trigger heavy reselection,
motion, new phase/state/mask or fallback. The committed rounded heavy checkpoint
must be identical in raw-H and rounded-H envelopes. The original WP2K ASH21
negative and WP2F timeout remain open. No public publisher, `.dat` sidecar, default,
dependency, production/data-license or broad native-H qualification is enabled.

## WP2L bounded continuation — staged heavy→H and independent audit (2026-11-20)

Built on `25a2484` under the unchanged `bb292e8` protocol and `0475f76` parent
ledger. The driver hashes ALL twenty retained parent artifacts before reserving
output and forwards only typed request/parent/authority, real incoming C, pinned
amide parameters and explicit backbone types. Retrospective native-reference/RMSD
fields stay in the I/O adapter and never enter construction. The scientific run
disables heavy search/rotation and SetDihedral; eighteen saved selected parents
continue to H planning without resampling. GLY remains N/A and MET still lacks the
declared eligible parent. No H-only fallback changes those denominators.

`research_decode.py` is a private known-root DTO transport, not pickle, `.dat`,
public JSON/API migration or source validation. Trusted annotation closure and
exact field sets select only known dataclass variants; JSON cannot name/load a
class. It rejects unknown/missing fields, wrong scalar/container/literal types,
bool-as-number, duplicate keys/set items and nonfinite/overflow numbers. Bounds
are 64 MiB, two million value/container nodes and depth 64. Driver reads are bounded
as well as hashed; absent/corrupt parents fail before reservation/science. Decoder
success alone establishes neither source provenance nor scientific acceptance.

`staged_completion.py` performs one complete-H proposal against the committed
ROUNDED heavy checkpoint. `staged_contracts.py` retains separate role-labelled
heavy and H arrays and source/parent/conditioning/H-candidate digest bindings.
"Raw" means raw H after rounded heavy, not globally unrounded heavy+H. Both
envelopes keep identical committed heavy points; original source observations are
untouched. Refused/partial H stages retain available evidence but have no accepted
combined result, no heavy reselection/movement and no phase/state/mask change.
There is no PDB materializer, `.dat` sidecar or public/default route.

`staged_audit.py` independently re-audits parent topology/grid/selection/baseline
metadata and recompiles H declarations/parameters (no coordinate generation), then
remeasures raw/rounded H geometry and conditional full-target CIP, exact rounding,
ownership/masks and envelope lineage. Proposal admission declaration was extracted
unchanged into the pure `construction.proposal_admission` helper for metadata
readback. All old control outputs remain byte-identical. Explicit pair accounting
covers every eligible pair with a generated atom in the source/heavy/H union,
excluding authoritative 1-2/1-3 paths: parent covers heavy-source/heavy-heavy, H
audit covers H-source/H-heavy/H-H. Incomplete H cannot claim complete-pair coverage.

Twenty entries are retained: **17 combined geometry/CIP passes**, **one rejected
H stage**, GLY N/A, MET unavailable. The seventeen passing cases contain **80 new
heavy atoms + 141 H**, with **173280** eligible pair counts summed across cases;
raw and rounded independently undergo seventeen H geometry and seventeen conditional
CIP audits each. Known heavy atoms stay fixed in both H envelopes. These are
case-specific geometry/integration results, NOT native-H accuracy or broad chemistry.

**Retained negative: 1UBQ A/PRO19.** The parent passes its existing local heavy
profile, but its generated CD lies **0.786839 A** from the N–incoming-C–CA plane
required by the declared PRO H interface (bound **0.05 A**). H admission returns
`invalid-input / fixed-constraint-conflict`, and H proposal returns
`unsupported / request-not-admitted` WITHOUT constructing H coordinates. There
are no raw/rounded H outputs for that case and it is NOT counted as a combined
pass. This exposes an incoming-peptide-interface gap in the local heavy proposal,
not a license to weaken the plane constraint, move observed atoms, reflect a
sidechain or replace the frozen parent after seeing an H refusal. Earlier PRO
failures and the separate WP2K ASH21 native-score worsening remain intact.

Independent readback disables all proposal/internal/joint-fit/search/rotation/
SetDihedral entry points, reconstructs DTOs from saved JSON and checks original/
prepared source transport for eighteen continuations, all twenty parent hashes, committed checkpoint roles,
H declarations/envelopes, measurements and the PRO refusal. Three retained readback
reports are byte-identical. Attempting to reuse the first report path hit the
expected exclusive-write refusal; the prior report was preserved and a fresh -02
report was used, followed by an identical -03 final readback with bounded evidence
reads. All **458 files** across twelve replay arms are byte-identical
(77 staged + 381 historical). Replays/readbacks and synthetic math tests are not
independent new scientific trials.

Verification: **44 new staged/decoder cases**, **73 passes** including the prior
conditioning tests; **254 split slow-boundary passes**; **3827 full-fast passes**,
three existing optional skips and 33 slow deselected. Scoped strict typing passes
31 selected files; source-bound nonincremental strict typing passes 32. The ambient
import diagnostic multiset remains exactly the same 793 legacy errors, not a global
typing pass. Ruff passes. See the
[validation record](chemical-reconstruction-heavy-h-validation.json) for evidence,
source/report hashes, all denominators and retained negative details.

**Next at WP2L (bounded heavy projection implemented below):** separately freeze an actual-neighbour/PRO-ring incoming-peptide geometry
strategy before new controls. Constrain construction to the real peptide interface
rather than retroactively weakening WP2L bounds or retrying heavy poses inside the
H stage. Preserve this v1 parent/refusal and compare explicitly labelled new requests.
Independent structures/folds/complexes, native-H/name/conformational quality,
measured/partial H, polymer/link/metal/ring chemistry, public publication/DatRecord/
defaults/dependency replacement and production/data-license gates remain open.
WP2F's large combined timeout remains unresolved. No scientific qualification or
production permission follows merely from this bounded integration milestone.

## WP2M — real port constraints and generated-only metric projection (2026-11-20)

[Protocol](chemical-reconstruction-port-projection-v1.md) frozen as `c1752c0`
from `65fce4d` BEFORE new projection controls. This is a new private heavy
proposal with separately bound append-only constraints, not a retry inside WP2L,
replacement of its frozen parent or fabricated torsion-grid lineage. No H is
generated here and passing projection does NOT establish complete heavy+H quality.

`planar_port.py` declares an exact typed real tertiary peptide-N interface:
incoming C, N, CA, generated CD; C/N/XC/CT types; neutral nonaromatic N with two
singly bonded internal carbon neighbours and no attached H/D; fixed unit-occupancy
real incoming C/N/CA and explicit covalent C–N link. It reuses the existing pinned
ff19SB scalar-row selector, selecting only exact C–N, C–N–CT, C–N–XC, CT–N–XC rows.
Additional constraints are 1.335 +/-0.10 A, 121.9/121.9/118 +/-12 degrees and a
0.05 A N/incoming-C/CA/CD plane. They APPEND to the original request; CCD internal
bond/angle authority is NOT replaced by force-field port targets. Explicit typing
is conditional, not protonation/atom-type inference; ALA chemical witnesses remain
distinct from actual source neighbour coordinates and full-polymer qualification.

`projection_contracts.py`, `projection_geometry.py`, `metric_projection.py` and
`projection_audit.py` implement a generic graph/constraint-driven generated-heavy
proposal, not a PRO positional patch. It accepts arbitrary whole/partial generated
heavy subsets within bounds (one target, <=16 atoms/48 variables, <=512 residuals),
preserves ALL source observations/context and refuses temporary/mobile ownership,
incomplete heavy inventory and unsupported/over-budget constraints. Variables are
local displacements in a proper fixed-observation frame; no observed atom is an
optimization variable. One optional SciPy `least_squares` solve uses frozen trf/
2-point/linear settings, 1e-10 tolerances, max_nfev 500 and +/-2 A component bounds;
independent raw AND rounded Euclidean per-atom motion cap is 2 A. Missing SciPy
is a retained refusal, not a dependency/install/default change or algorithm fallback.

The objective uses ALL instantiated target heavy graph bond/angle metrics and
explicit distance/angle/plane/ordered-stereo/exclusion constraints, scaled by their
unchanged authority tolerances. There is no native reference, H outcome, empirical
prior, energy/ranking, positional pull to native, random seed, multistart or hidden
retry. Fixed-only residuals cannot be repaired. Existing ordered stereo measurement
was extracted into `measurement.ordered_stereo_volume` without changing its
normalization/parity semantics. Acceptance requires solver convergence AND existing
independent raw/rounded geometry/constraint/clash/stereo checks, binding, rounding
and motion caps; objective decrease alone never establishes a pass. The ordinary
single-proposal constructor rejects the distinct projection strategy.

The prospective three-source declaration was first file-order interior PRO in
chain A of full retained **1UBQ, 1FR2 and 1A3N**, always CB/CG/CD. Exactly **one**
projection executes and passes: **1UBQ A/PRO19**. Its rounded distance from the
required real incoming plane changes **0.786839 -> 0.0000551 A** (raw 0.0000920 A),
with maximum generated-atom motion **0.855725 A** raw / **0.855648 A** rounded.
SciPy 1.18.0 reports nfev 7 and convergence; squared residual decreases
249.362019 -> 1.062339. Original observations, state/mask and source transport remain
unchanged. This does NOT replace the historical WP2L parent or establish H geometry.

**Retained negative native outcome:** exact-name rounded heavy RMSD worsens
**0.499312 -> 0.592613 A**. Native coordinates were extracted only AFTER projection
returned, and were not solver inputs or required improvement targets. Correct
port geometry is not proof of native conformation, superiority or an energy minimum.
**1FR2 A/PRO47** has a passing old heavy baseline but is refused BEFORE projection:
its incoming HIS has no exact RTP template (`actual-incoming-template-unresolved:HIS`).
No HID/HIE/HIP is silently selected. **1A3N** is refused by source preparation
BEFORE target selection (`explicit-altloc-selection-required`); no alternate
structure/chain/altloc is substituted. Both refusals remain in the denominator of
three, and neither is a failed executed solve or a projected/H success.

The initial driver stopped on an unhandled missing-HIS KeyError after completing
1UBQ; 1FR2 projection and 1A3N had not executed. That partial `controls-01` remains
preserved. The follow-up converts missing exact templates to an explicit refusal
without chemistry/solver changes; unchanged 1UBQ replays byte-identically, not as a
new trial/start. Initial readback also found a top-level declaration-key collision:
state declaration and port declaration are now separate keys. `controls-02` stays
preserved; `controls-03` is a metadata-only correction retaining EXACT requests,
plans, coordinates, audits, scores and dispositions, with no solving. The current
driver reproduces that canonical evidence byte-for-byte. See the
[validation record](chemical-reconstruction-port-projection-validation.json) for
the interruption/correction manifests, source/report hashes and all denominators.

Saved readback forbids the optimizer and coordinate constructors. It checks all
three original source byte sets, two prepared-source transport pairs, four old
baseline raw/rounded audits, two projection audits, source/port declaration and
request/plan/movement/rounding/cost bindings, actual-source native references and
four native score recomputations. All **467 files** across thirteen replay arms
are byte-identical (9 projection + 458 historical). Replays, math tests and
readbacks are regression/integrity evidence, not independent new scientific trials.

Verification: **27 new cases**, **100 focused passes** with staged/conditioning,
**281 split slow-boundary passes**, **3854 full-fast passes**, three existing
optional skips, 33 slow deselected. Ruff passes; scoped strict typing passes 36
selected files and source-bound nonincremental strict typing passes 37. Ambient
typing retains exactly the same 793 legacy diagnostics, not a global pass.

**Next at WP2M (implemented below):** explicitly design projected-parent H conditioning/lineage and combined
constructor-free auditing, then freeze that continuation BEFORE new H controls.
Do not cast projections to torsion-grid results, change checkpoint observations
into measured source, or weaken WP2L's plane to enter its adapter. Independently
resolve incoming type/state authority (without silently selecting histidine states)
and separately declare any altloc-selected input before new controls. Keep the
present three-source refusals/native worsening and all historical negatives.
Broader full/partial masks, retained complexes, real-polymer/native-H/name quality,
public materialization/DatRecord/default/dependency replacement and production/data-
license gates remain open; WP2F's large combined timeout is still unresolved.

## WP2N — explicit projected-parent H conditioning and combined audit (2026-11-20)

[Protocol](chemical-reconstruction-projected-h-v1.md) frozen as `24c8eb1` from
`d6b090d`; [parent ledger](chemical-reconstruction-projected-h-parents-v1.json)
committed as `2c541b5` BEFORE new H controls. All three WP2M `controls-03` artifact
hashes/dispositions and the ONE passing rounded-heavy signature are pinned. The
continuation does not project/search/sample again, change a state/mask/target,
choose an alternative H phase or replace any old parent/refusal.

`ProjectedHeavyParent` explicitly binds original source, port-constrained request,
full projection result, peptide authority and actual port declaration/parameters.
It has its own tagged digest and is NOT a ConformerSearchResult. The separate
`ProjectedConditionedRequest` is a sibling of HeavyConditionedRequest, not a
PreparedContextRequest. It binds the complete projection and rounded checkpoint
with a new snapshot/origin tag. Numeric H observations contain original source
plus generated-heavy conditioning; the latter stay GENERATED in outer provenance.
Generic HEAVY/HYDROGENS separation, source/state/link/pH/constraint prefix, complete
heavy and H masks, units/occupancy/rounding and no temporary/mobile ownership are
preserved. This transport contract is not scientific qualification by itself.

The old conditioning scope validator was extracted as a shared pure function,
preserving old fields, digests, errors and TORSION-only admission. It was NOT
broadened to accept a projection. The new type explicitly uses PROJECTION and
inherits fractional context only from its genuine original PreparedContextRequest
proof. Source transport remains unchanged and rejects generated conditioning with
`prepared-context-request-required`. There is no measured-source relabelling.

`projected_hydrogen_audit.py` first rebinds the exact actual-port constraints and
parameter/declaration authority, original baseline plan, full source/projection/
anchor/geometry/movement/rounding/solver/objective evidence using constructor-free
audits. Then the existing declared/extended/joint/source-metric H compiler plans
one complete-H proposal at the SAME committed rounded heavy points.
`projected_hydrogens.py` retains a distinct result kind with separate original,
port-request and typed-parent digests, plus role-labelled heavy/H envelopes.
Raw means raw H AFTER rounded heavy; both envelopes retain exact identical heavy
coordinates. Failed/partial stages keep available evidence without accepted output,
movement, reselection, phase search, relaxation or a fallback.

The generic bound-H measurement body was extracted from WP2L into
`staged_audit.measure_bound_hydrogens`, not duplicated or replaced with torsion
admission. Final independent auditing rechecks declaration/H parameters, actual
union raw/rounded geometry, conditional target CIP, rounding, every role/digest
and exhaustive pair accounting. All old policies remain unchanged: heavy 0.10 A /
12 degrees; H 0.02 A /5 degrees; separation 0.7 A; H/heavy planes 0.005/0.05 A;
minimum ordered stereo 0.05. No force-field energy or native-H score is added.

Of three frozen entries, **one** is eligible and executes **exactly one H proposal**:
**1UBQ A/PRO19 passes both raw/rounded geometry and conditional CIP**. Its candidate
contains **3 generated heavy atoms + 7 H**; CA is conditionally labelled S in both
audits. The rounded-heavy signature is unchanged from WP2M in both final envelopes,
and all original observations remain fixed. Pair accounting includes **6579** unique
eligible pairs: 1963 heavy-source, zero heavy-heavy after graph exclusions, 4592
H-source, six H-heavy and eighteen H-H. Parent auditing covers heavy pairs and H
auditing covers every H pair. This is one known-negative continuation, not broad
complex/native-H/name or actual-neighbour/full-polymer qualification.

**1FR2 and 1A3N remain parent-unavailable** with their unchanged incoming-HIS-
template and explicit-altloc-selection refusals; no H-only fallback is attempted.
WP2M's native heavy RMSD worsening **0.499312 -> 0.592613 A** remains in the copied
parent artifact. Native-reference/RMSD fields never enter the H constructor. The
historical WP2L torsion-parent PRO refusal is NOT reclassified as a pass: this is
a distinct port-constrained projected request and typed parent lineage.

Independent readback disables heavy/H constructors, optimizer, search, rotators,
joint fits and SetDihedral. It checks all parent hashes/source bytes, prepared-source
transport/refusals, typed parent and checkpoint bindings, H plans/envelopes, geometry,
CIP and pair coverage. A guarded replay records ONE H proposal with all heavy
solve/search/rotation disabled. All **479 files** across fourteen replay arms are
byte-identical (12 projected-H + 467 historical), including old WP2L and WP2M
negatives. Replays/readbacks and synthetic math tests are not new scientific trials.
See the [validation record](chemical-reconstruction-projected-h-validation.json)
for hashes, denominators, guard evidence and exact unchanged parent references.

Verification: **29 new cases**, **129 focused passes** with projection/staged/
conditioning, **310 split slow-boundary passes**, **3883 full-fast passes**, three
existing optional skips and 33 slow deselected. Ruff passes; scoped strict typing
passes 40 selected files and source-bound nonincremental strict typing passes 41.
The ambient import diagnostic multiset remains the exact 793 legacy errors, not
a global typing pass. Contract tests corrected tagged-vs-plain digest comparisons
and a wrong hard-coded H-name expectation before the scientific run; no source,
state, mask, geometry, bound or authority was changed to obtain the observed pass.

**Next at WP2N (implemented below):** separately declare incoming atom-type authority for unresolved source
labels, using existing variant/chemical authorities and without silently choosing
histidine protonation. Any state-invariant relevant type proof must be explicit,
not a guessed template substitution. Declare altloc-selected inputs independently
before new controls; do not alter the present cohort's refusal denominator.
Broader independent structures, full/partial masks, retained complexes, real-polymer
and native-H/name/conformation quality remain scientific gates. Public API/CLI/
Homology/GUI/materialization/DatRecord, default/dependency replacement and production/
data-license approval remain disabled. WP2F's combined slow timeout, old ASH/PRO
failures and native-score worsenings remain preserved.

## WP2O — state-invariant incoming carbonyl type evidence (2026-11-20)

[Protocol](chemical-reconstruction-incoming-type-v1.md) committed as `ca644ed`
BEFORE new v2 controls; [validation](chemical-reconstruction-incoming-type-validation.json)
records retained outputs/checks. This bounded slice continues on the persistent
branch from `502a8d9`. The user additionally requested a version bump: synchronized
metadata is **0.10.2**, not a published release, main merge or public-backend approval.

`incoming_type.py` uses the existing RTP parser and AMBER_VARIANT_TO_PARENT owner.
The complete 27-template nonterminal catalog is pinned by full atom rows (including
charges), normalized bonds and impropers, not a convenient HIS subset. Canonical
labels inspect every mapped variant and the parent template when present; explicit
AMBER labels inspect exactly that literal template. Unknown, terminal, other-
namespace labels, changed owner/catalog, incomplete families and incompatible
carbonyl topology/types fail closed. HIS proves a common **C** type over
**HID/HIE/HIP** without choosing a tautomer/protonation state. HID/HIE C charges
are **0.5973**, HIP is **0.7341**: no partial/formal charge is transferred and
`selected_state`/`assigned_charge` remain None. Donor chemistry stays opaque.

The pinned canonical CCD supplies ONLY the local neutral/nonaromatic C/CA/O and
OXT/HXT leaving footprint with C–CA single/C=O double bonds. It does not assign
whole-HIS chemistry, H inventory, probabilities or full-polymer state. The actual
directed observed peptide C–N link, fixed core observations, complete observation
digest and source/preparation/request hashes are bound into a distinct proof.

`incoming_source.py` independently rebuilds the existing probe/source transport
and reparses the literal donor label through the existing PDB adapter. It includes
C-touching source annotations, including same-residue unassessed CONECT, and refuses
extra carbonyl attachments. The source-byte audit is mandatory before science and
on saved readback: a self-consistent proof with a forged HIS→HID label can pass the
pure shape/type check but MUST fail this audit. Tests explicitly retain that
distinction. Withheld target coordinates never enter type proof or proposal inputs.

`TypeProvenPlanarPortDeclaration` has its own v2 digest and carries the proof.
The shared scalar port constraints revalidate it against the exact original
request; their physical numbers remain unchanged (provenance labels differ).
Projected-parent/H audits rebind it again before using the existing compiler.
V1 fields/digests/default behavior and all historical drivers remain unchanged;
there is no silent upgrade or new public state/schema/CLI/Homology/GUI capability.

The new three-entry v2 continuation retains the SAME first interior chain-A PRO
targets and whole CB/CG/CD masks. **1UBQ PRO19 and 1FR2 PRO47** each execute one
unchanged baseline, one bounded heavy projection and one complete-H proposal;
both pass raw/rounded heavy/H geometry and conditional target CIP. There is no
H-dependent heavy movement/reselection/retry. **1A3N** remains refused before
baseline/projection/H with `explicit-altloc-selection-required`. No altloc was
selected to alter the frozen denominator. The old v1 incoming-HIS refusal and
WP2L torsion-parent refusal remain unchanged, not retroactively passed.

Native references were extracted only AFTER both proposal phases completed.
**Negative native accuracy:** rounded heavy RMSD worsens **0.499312→0.592613 Å**
for 1UBQ and **0.487316→0.618315 Å** for 1FR2. The 1UBQ numbers/coordinates match
the historical projection; this is a regression, not a new independent trial.
The new HIS context is a prospective new-policy continuation, not evidence of
general family/mask/complex quality or native-H/name accuracy. Each H envelope
contains three generated heavy atoms and seven H with unchanged observations;
pair accounting totals 6579/16869 eligible pairs for 1UBQ/1FR2 respectively.

Independent saved readback reloads pinned catalog/CCD/port/H authorities, verifies
literal labels and source bytes, original/prepared transport, proof/parent/masks,
projection/H audits, conditional CIP/pairs and postproposal native scores with
all coordinate constructors/solvers/search/rotators disabled. **488 replay files**
are byte-identical across fifteen arms (9 new + 479 historical). No test/replay
counts as an independent scientific trial.

Verification: **56 new tests**, **185 focused**, **366 split slow-boundary** and
**3939 full-fast passes**; three existing optional skips and 33 slow deselected.
Ruff and scoped strict typing pass (43 selected files); source-bound strict typing
passes 44. Ambient strict mypy is NOT green: it preserves all 793 prior errors
and newly reaches **21 existing diagnostics in unchanged rtp_parser.py** (814
total), not 21 new implementation errors. These are visible, not suppressed.
GUI typecheck/tests were attempted but this checkout lacks `tsc`/`vitest` (no
installed GUI development dependencies); metadata checks do not imply GUI passes.

**Next at WP2O (implemented below):** separately freeze a broader independent structure/missing-mask cohort
and quality metrics beyond geometry; do not choose a cohort to obtain passes.
Explicit altloc-selected source admission is a separate declared input path.
Retain both native-score worsenings, WP2F timeout and historical negatives.
Production/data-license gates, public materialization/DatRecord, defaults and
dependency replacement remain closed.

## WP2P — retained-context three-arm PRO mask comparison (2026-11-21)

[Protocol](chemical-reconstruction-comparison-v1.md) and
[cohort](chemical-reconstruction-comparison-cohort-v1.json) committed as **2dc9a81**
from `a1c1094` BEFORE admissions/proposals/reference scoring. User approved the
comparison; version remains 0.10.2. No public/default/dependency/materialization
change, release/main merge or production/data-license approval.

Enrollment: raw unchanged **1TIM A/PRO2, 1CRN A/PRO5, 2CI2 I/PRO25**, selected by
first file-order ATOM chain then first interior PRO. Each uses masks **CD**,
**CG/CD**, **CB/CG/CD**: nine dependent cells on THREE source systems, not nine
independent proteins. Sources differ from WP2M/O but appeared in older research;
they are not unseen/blinded data. No residue substitution, crop, altloc selection,
repair or threshold change. Full observed context, heterogens/waters, chain case,
insertion codes and source metadata remain retained.

`template_comparison.py` is a distinct private seeded-PDBFixer heavy arm, NOT a
fabricated graph/torsion/projection Candidate. Its input adapter removes only exact
masked atom/affected annotation records and retains the removed lines. The engine
receives only source-bound masked bytes. Existing seeded helper runs once per cell
(internal seeds 1..5), on Reference for controlled comparison, not production.
Missing-residue insertion/unrequested terminal additions/context completion are
disabled. Exact temporary topology coordinates, dependency/resource provenance,
known movement and global L assertion are retained. No H, reflection, relaxation,
ligand stripping, native reference or independent-seed claim. This is bare scoped
PDBFixer, not the full legacy Modeller/chirality-safe preparation pipeline.

`candidate_audit.measure_additions` and `heldout_scoring.measure_heavy_holdout`
factor shared measurement logic without changing existing candidate bindings,
findings or digests. `comparison_metrics.py` measures all arms under the SAME v2
port-constrained request/policy, independently of their constructor's own admission.
It reports raw/rounded geometry, exact-name fixed-frame heavy RMSD/max displacement,
unique generated-involving severe-overlap pairs below 0.7 A and minimum eligible
separation. This is NOT a vdW/MolProbity clashscore. No phase/symmetry fitting or
native-based ranking. References are extracted only after all three available
proposal phases and auxiliary H return. Incomplete arms have no partial RMSD.

All **nine** sources/masks admit; original proposals execute nine times and pass
their OLD own geometry **7/9**. **1TIM-CD and 2CI2-CD** reject before projection
(raw/rounded retained and scored); no repair or re-start. The seven eligible
projections and seven auxiliary complete-H proposals pass raw/rounded declared
geometry and conditional target CIP. PDBFixer executes nine helper calls, produces
nine complete heavy snapshots, passes global L and the 1e-4 A known-motion guard.
Neither PDBFixer nor the original arm constructs H; no H/native-H superiority claim.

Common v2 heavy geometry (same in raw and rounded): **original 0/9, projection 7/7,
PDBFixer 3/9**. Original own-vs-common pass counts differ because the original
constructor did not receive the new port constraints; both measures remain visible.
There are zero <0.7 A eligible overlap pairs in all complete phases, not proof of
full steric quality. Native-reference geometry diagnostics themselves fail for all
three 1TIM and all three 1CRN masks, and pass 2CI2; that is retained, NOT filtered
away or used to relax bounds. These are authority/bound compatibility diagnostics,
not proof that the deposited native structures are chemically invalid.

Rounded exact-name RMSD (A):

| Cell | Original | Projection | Seeded PDBFixer |
|---|---:|---:|---:|
| 1TIM CD | 0.507966 | unavailable: own baseline rejected | 0.429533 |
| 1TIM CG/CD | 0.720249 | 0.352924 | 0.676946 |
| 1TIM CB/CG/CD | 0.581391 | 0.203310 | 0.829671 |
| 1CRN CD | 1.063636 | 0.238176 | 0.239240 |
| 1CRN CG/CD | 1.156250 | 0.190062 | 1.025214 |
| 1CRN CB/CG/CD | 0.927782 | 0.145704 | 0.818212 |
| 2CI2 CD | 0.870142 | unavailable: own baseline rejected | 0.203276 |
| 2CI2 CG/CD | 0.873831 | 0.128193 | 0.790702 |
| 2CI2 CB/CG/CD | 0.711241 | 0.124589 | 0.678791 |

On the explicitly named seven complete pairs, projection RMSD is lower in 7/7
than both comparators (raw and rounded). Rounded median paired deltas are
**-0.745637 A vs original**, **-0.626361 A vs PDBFixer**. The 1CRN-CD margin vs
PDBFixer is only ~0.0011 A: do NOT generalize it into a meaningful accuracy claim.
PDBFixer vs original improves in 8/9 and worsens at 1TIM whole-sidechain. These are
descriptive nested-mask observations, not statistical/general superiority. The two
unprojected CD-only cases remain in denominator nine. Older 1UBQ/1FR2 projection
worsenings remain unchanged and contradict any blanket improvement claim.

Constructor-free saved readback reopens pinned sources/authorities/masks and checks
all proof/source/parent/geometry/CIP/native scores, template temporary snapshots,
known motion/global L, resource/version provenance and rounding. Only metadata
Topology is built for the shared global-L detector; PDBFixer, heavy/H constructors,
rebuild helper, optimizer/search/rotators are disabled. Descriptive paired accounting
is generated from independently re-audited artifacts. All **525 files** across
sixteen replay arms are byte-identical (37 new + 488 historical). Replays/synthetic
tests are not independent scientific trials. See
[validation record](chemical-reconstruction-comparison-validation.json).

The first full-fast run found five inventory assertions because the new private
PDBFixer site was not registered. A separate
[additive inventory amendment](../research/pdbfixer-usage-inventory-comparison.json)
records exactly +1 constructor/+1 seeded-helper/+1 discovery method. All old
production source records and historical inventory JSON files remain unchanged;
historical tests now compare their historical scope, and a new current-inventory
test checks the full added dependency. No broad skips or hidden baseline drift.

Final verification: **3964 full-fast passes**, three existing optional skips,
33 slow deselected; **209 focused**, **390 split slow-boundary** and **34 final
inventory/comparison** passes. Ruff passes. Scoped strict typing passes 45 selected
files; source-bound nonincremental strict typing passes 46. Ambient mypy preserves
the exact **814** old diagnostic lines (no new/removed diagnostics), not a global
typing pass. Maps, version 0.10.2, generated CLI/GUI, fixture/source/report/JUnit
hashes, local links and whitespace checks pass. No GUI source/dependency changes;
the previously reported missing GUI dev dependencies are not presented as passes.

**Next at WP2P (diagnosed below):** diagnose the two CD-only original-constructor failures against generic
ring closure and fixed-observation authority, without changing this cohort's
results. Then predeclare an all-residue/full-complex mask expansion with matched
geometry/native metrics; current PRO data does not qualify other residues, real
neighbour/full-polymer chemistry, experimental H/name quality or public integration.
Preserve native-reference deviations, previous negative outcomes, WP2F timeout,
ambient typing failure and production/data-license gates.

## WP2Q — constructor-free diagnosis of CD-only rejections (2026-11-22)

[Protocol](chemical-reconstruction-closure-diagnosis-v1.md) and
[saved-artifact ledger](chemical-reconstruction-closure-diagnosis-inputs-v1.json)
committed as **ab3fa5d** from `6810f76` before new diagnostic measurements. User
approved diagnosing the two WP2P failures, not changing their outputs or enabling
a different constructor. Version stays 0.10.2. All nine saved cells are retained,
including 1CRN-CD and all six larger masks. Zero new coordinate proposals.

`closure_diagnostics.py` is a separate read-only scalar/frame/graph service; it does
not modify existing compilers, constructors, audits, admission, state/variant/
chemical authorities or masks. `measure_terms` reports actual bond/angle/explicit
constraint values and bounds with fixed/generated roles, preserving the existing
independent audit's findings. Scalar measurements not reached by an early admission
failure stay separately labelled, never invented as emitted candidate findings.
`trace_frames` reports the saved constructor's intended length/angle/torsion and
observed residuals, plus graph-cycle edges not enforced as placement lengths.
`necessary_support` uses outward-rounded conservative distance/cosine interval
arithmetic, NOT new points or a jointly feasible-pose proof.

**Measured cause:** CD-only construction uses **CA–CB–CG -> CD** in all three
systems. Its three intended raw metrics are reproduced to floating precision
(<2e-15 A length, <6e-14 degrees angle/torsion). The cyclic **N–CD** edge is NOT
that frame's length edge. The validator still enforces it; this is a mask-dependent
tree-frame limitation, not a missing chemical bond or an `extend`/rounding error.

Allowed N–CD is **[1.38664858, 1.58664858] A** (authority 1.48664858 +/-0.10).
**1TIM-CD** raw/rounded measures **1.37774001/1.37829569 A**;
**2CI2-CD** measures **1.35426837/1.35452169 A**. The ONLY own-request violation
for each is that N–CD length, already too short before rounding. Fixed-only own
terms pass. **1CRN-CD** uses the same frame and its otherwise-unenforced N–CD is
1.53623511 A raw, inside the old interval. In all six larger masks CD instead
uses C–CA–N and CG uses C–CA–CB, shifting the non-length-enforced ring edge to
CG–CD. Their old passes are not evidence of a general joint ring-closure solver.

Necessary two-neighbour distance/cosine tests pass for all three CD-only sources,
but do not establish full joint feasibility. Separately, retained native-reference
additions pass the complete OLD assessed heavy audit for ALL nine cells without
moving observations: a post-hoc original-scope witness, never constructor input.
For COMMON v2 scope, 1TIM's native CD plane distance is 0.19797725 A and 1CRN's
is 0.23717150 A versus 0.05 A; 2CI2's 0.03286470 A passes. Preserve that authority/
bound compatibility distinction, not a claim that deposited structures are invalid
or permission to loosen the plane bound. Both old projection/native worsenings stay.

The [research report](../research/chemical-reconstruction-closure-diagnosis.md)
provides raw/rounded per-term numbers, own/common separation, comparator/refusal
details and limitations. The [validation record](chemical-reconstruction-closure-diagnosis-validation.json)
binds code/protocol/ledger/artifacts/checks. Diagnostic execution and independent
saved readback disable 29 known constructor/rebuild/solver/search/rotation entry
points, including extend/two_angle_tip and PDBFixer; only metadata Topology for the
existing global-L reader is allowed. Old source/proof/parent/H/template/native
qualification runs first. All actual diagnostic tables reconcile with the old
audits, with no unexplained or scalar-only findings. Old 9/7/2 accounting and
525 replay-file evidence remain unchanged; scientific controls are NOT rerun.

Verification: **26 new tests**, **133 focused**, **426 boundary** and **3990
full-fast passes**; three existing optional skips and 33 slow deselected. Ruff
passes; scoped strict typing passes 46 files and source-bound nonincremental strict
typing passes 47. Ambient typing preserves the exact 814 old diagnostics, not a
global pass. Maps/version/generated CLI/GUI/local links/whitespace and all frozen
protocol/ledger/code/report/artifact/JUnit hashes verify. WP2P's unchanged validation,
nine source-code bindings, five retained artifact pins and all 525 original/replay
file pairs were checked without rerunning science. Prior GUI dependency state is
not relabelled as a GUI test pass.

**Next at WP2Q (contract slice below):** separately freeze a generic cycle-aware generated-subgraph construction
and admission contract, covering full missing subsets in retained complexes. Do
not special-case PRO/CD, move observations, supply native/template poses, silently
pass rejected baselines into the existing projector, or retroactively replace
WP2P parents/results. Actual constructor changes require a prospective protocol
and independent raw/rounded geometry/chirality/refusal validation. Public/default/
dependency/DatRecord and production/data-license gates remain closed, as do broader
native-H/name/full-polymer/complex qualification. Preserve WP2F timeout and ambient
typing/GUI dependency states separately.

## WP2R0 — generic cycle-aware problem/admission contract (2026-11-23)

[Protocol](chemical-reconstruction-cycle-contract-v1.md) committed as **0087f76**
on 2026-11-22 from `9abfd30`, before metadata controls. User approved starting the
cycle-aware constructor with its contract/protocol. This slice compiles PURE
source/graph problems; numerical initializer/solver R1 remains a separate gate.
Version stays 0.10.2. No new candidates, native scores, PDB output, H integration,
materialization/DatRecord, public/default/dependency or production/data-license change.

`cycle_contract.py` defines standalone immutable `CycleConstructionProblem`,
`CycleCoverage`, `CycleMetric`, `GeneratedBlock` and `CyclePlanningAdmission` records.
They are NOT GeometryPlan/ProjectionResult/ConformerSearchResult or generated-
conditioning request subclasses. Inputs are source request, explicit observed
frame and caller-declared extra constraints ONLY: no baseline/seed/candidate/
native/reference/score fields. Every execution/geometry/source-coverage/MD-ready
property is False. Compiling a valid problem does not qualify a reconstruction.

The compiler reuses exact domain identities, selected ChemicalState/graph,
admission, authority geometry/measurement and the generic cycle-edge classifier.
There is no PRO/CD or canonical atom-name rule. It compiles EVERY target heavy
bond/valence angle and original/extra constraint, fixed/generated roles, ALL heavy
cycle edges and their generated-involving subset, and complete connected generated
blocks with observed boundary edges. Separated missing islands remain one joint
problem, not independent fitted spans. Ring branches remain generated variables.

Initial technical envelope: one resolved heavy target in its full retained context,
1..16 generated atoms, <=64 target heavy nodes/128 heavy edges/512 metric and
constraint scalar terms. Full canonical sidechain subsets fit this planning budget;
this is NOT all-chemistry scientific support. Observed target + generated must equal
the heavy graph. Refuse temporary/mobile ownership, target measured H/D, unowned
missing atoms, ambiguous chemistry/unsupported links, generated external links
without geometry authority, absent generated-involving cycles, unanchored generated
fragments, invalid fixed frames, unsupported periodic torsion/metric intervals and
fixed-only graph geometry incompatible with the frozen profile. No scope expansion
to pass a source; no claim that a deposited source is chemically invalid.

Source observations/state/links/pH/masks/constraint prefix are exact. Effective
constraint requests get distinct `cycle_construction_*` provenance, never old
`metric_projection_*` tags. Prepared opaque/fractional context retains its original
proof and cannot become owned, constrained or generated. Nested conditioning/
projection/cycle sources refuse. Element-token case follows existing admission;
chain IDs, insertion codes and occurrence remain exact and case-sensitive.

Derived coverage is recomputed and checked by canonical digest, not Python numeric
equality (which treats 12 and 12.0 or True and 1 as equal). Cached metric/cycle/
boundary/frame/source tampering fails. Strict private JSON registers TWO new
standalone roots only; old Strategy values, GeometryPlan variants, bounds/readers,
constructors and passing-parent projector gate remain unchanged. The codec's
source hash changes explicitly for that registry extension; historical hashes are
preserved as historical evidence rather than silently replaced.

Planning controls independently rebind the SAME nine WP2P tracked source/mask
inputs with existing source, explicit PRO state and incoming-type/byte authorities.
The compiler never receives their saved coordinates/native scores/baseline statuses.
All nine return **planned-contract-only**, not geometry-passed. All five ring edges
remain represented; CD/CG-CD/CB-CG-CD masks have **2/3/4** generated-involving
cycle edges and **1/2/3** variables. Both old rejected CD-only poses remain rejected;
no reconstruction attempts or H calls occurred. Constructor/initializer/optimizer/
PDBFixer/search/rotator/native-reference entry points are disabled for control
execution, exact saved readback and metadata replay.

Contract tests include all seven nonempty PRO sidechain subsets, noncontiguous
generated islands, complete aromatic/fused TRP/HIS/PHE/TYR and ring branches,
an isolated resolved free-molecule graph, opaque/fractional complex context and
renamed synthetic graph/atom identities. These are shape/transport/admission tests,
not geometry/native qualification of those chemistries. They also retain refusals,
source immutability, fixed-authority conflicts, budgets, unsupported constraints,
digest/numeric-representation tampering, nonfinite frame arithmetic and the old
rejected-parent projector refusal. No source asset or dependency was added.

See [validation](chemical-reconstruction-cycle-contract-validation.json) for exact
code/artifact/check hashes and historical readback verification. Ambient typing,
GUI dependency state, WP2F timeout, v1/altloc refusals and native-score worsenings
remain separate open states, not converted to passes by problem compilation.
Final full-fast: **4,045 passed**, three existing optional Torch/Biotite skips,
33 slow deselected; focused/boundary **217/481 passed**, including 55 new tests.
All 11 metadata replay files and 525 historical replay pairs are byte-identical.
Scoped/source-bound strict typing passes 47/48 files; ambient remains the same
814 errors. Agent maps, versions/generated specs, fixture/link/hash/whitespace
checks pass. No numerical construction or scientific repair is claimed.

**Next at WP2R0 (prospective freeze below):** freeze a distinct initializer provenance DTO and refusal policy,
deterministic starts/branch handling, solver/objective/budgets/movement caps,
context/separation treatment, immutable-observation/raw/rounded/global-L checks,
trace retention and an independently declared comparison cohort BEFORE any new
coordinates. A rejected numeric start cannot be called a passing old parent;
the old projector gate is not relaxed. H-parent integration/publication and broader
native/full-complex qualification remain separate later gates. Do not turn this
planning contract into a PRO/CD patch or production/backend replacement.

## WP2R1 — prospective numerical protocol only (2026-11-26)

User approved proceeding with the next prospective protocol. The
[protocol](chemical-reconstruction-cycle-solver-v1.md) and
[cohort/settings ledger](chemical-reconstruction-cycle-solver-cohort-v1.json) were
committed as **26dd7ed** from `4565ac8`, BEFORE any R1 initializer coordinate,
optimizer call or scientific execution. Identity-only target discovery used the
existing first-chain/first-interior selector, no geometry/native-quality filter.
Version stays 0.10.2; all scientific runtime sources/fixtures/FF remain unchanged.

The declared initializer is `boundary-harmonic-orbit-v1`: solve a bond-length-
weighted graph Dirichlet system against fixed observed target-heavy boundaries,
then add eight explicit sign/quarter-turn orbital perturbations in the observed
frame. It consumes ONLY CycleConstructionProblem, not comparator/reference/native/
rotamer/fitted-ideal coordinates. It is an artificial start, not a passing old
parent or physical conformer library. No automatic start replacement, deduplication,
success short-circuit or old projector gate change. Refused/failed starts stay visible.

The frozen numerical plan specifies all metric/constraint/context residuals,
normalization/weights, SciPy TRF settings, 600 nfev and 50,000 optimizer-residual-call
ceilings per initialized branch, eight branches, exact immutability and 8 A raw/
rounded per-generated-atom start-relative movement cap. This is NOT the old 2 A
projection cap or a claim of small physical motion. Full retained context stays
present; only far pairs with a movement-ball proof may be omitted numerically,
and independent final separation checks use the complete observation inventory.
Nonzero plane lower bounds and periodic torsions remain explicit numerical-profile
refusals rather than silently omitted semantics. Singular/nonfinite geometry fails
the labelled branch; no repair/fallback/force field/observed motion.

Independent raw/rounded geometry/global-L/transport/movement audits, separate
initializer provenance/result/trace roles and canonical bindings are specified,
NOT implemented by this freeze. Solver success alone is insufficient. Selection
uses geometry-approved branches and objective/movement/index, never native RMSD.
Constructor-free saved readback and a separately labelled initializer-only replay
are distinct checks; the latter is not another scientific sample.

The denominator is **30 cells on three known systems**, not 30 independent proteins:
all seven PRO CB/CG/CD subsets on unchanged 1TIM/1CRN/2CI2 (21), plus full PHE/TYR/TRP
sidechains in the same first chains (nine). The literal 1CRN TRP absence remains
declared without a replacement site. Identity presence is NOT source admission.
The old nine PRO cells are retrospective regressions, not unseen validation.
The new-constructor, original graph-internal and separate seeded-PDBFixer arms have
common source-bound measurements, no new H/projector calls, and delayed exact-name
native scoring only after all available arms/branches return. No required pass/win
rate, symmetry/fitting, threshold tuning, hidden source crop or mask enlargement.

Protocol metadata tests pin the documents, sources, selectors, inherited authority
assets, masks/settings/denominators and historical lineage. **18 metadata tests and
100 combined protocol/R0/projector regressions pass**, Ruff passes. No initializer,
solver or 30-cell scientific controls executed. No full-fast/typing/GUI rerun is
claimed for this documentation/test-only slice; R0's 4,045 fast passes and unchanged
814 ambient errors are retained historical evidence, not new measurements.
Final maps/version/generated/fixture/link/hash/whitespace checks are recorded in
`tmp/chemical-reconstruction-cycle-solver-v1/documentation-quality.md`.

**Next at the protocol freeze (initializer slice below):** implement the frozen initializer and distinct provenance/refusal DTOs,
joint solver, independent raw/rounded/global-L/context validator and bounded trace/
readback, with synthetic/generic-ring/nonleakage tests. Bind code/environment/test
hashes BEFORE running the declared cohort. Preserve R0 admission, old strategies,
codec variants/bounds and projector/H gates; new standalone roots only if needed.
Do not claim the protocol itself restored any missing atom or qualified native/H/
full-complex chemistry. H-parent/publication/public/default/dependency and licensed
production gates remain separate and closed.

## WP2R1A — executable initializer/provenance slice only (2026-11-26)

User approved implementation after the frozen R1 protocol. This first slice adds
`cycle_initialization.py`, NOT the complete R1 numerical engine. See
[validation](chemical-reconstruction-cycle-initializer-validation.json) for code,
artifact/environment/JUnit hashes and remaining gates. The protocol/ledger remain
byte-identical to **26dd7ed**; version stays 0.10.2. No public/default/dependency,
H/DatRecord/materialization/publication or production/license changes.

The initializer accepts ONLY CycleConstructionProblem. It builds the explicit
right-handed observed frame and complete generated-variable Dirichlet system from
scalar target bond lengths and observed heavy boundaries; solves once with NumPy
float64 direct solve; checks the frozen 1e-10 A^-1 equation residual; and emits all
eight declared sign/quarter-turn orbit starts. Generated islands remain part of one
system, not independently fitted spans. No ideal-pose overlay, external candidate,
native/reference/PDBFixer/rotamer start, optimizer, pseudoinverse, jitter, retries,
deduplication or success short-circuit. Existing context/masks/observations/state/
links/fractional proof remain exact and fixed.

CycleObservedFrame/CycleHarmonicSystem/CycleStart/CycleInitializerRecord bind source,
observations, graph, constraints, exact variable/anchor order, matrix/RHS, length
scale, saved harmonic solution, equation residual, branch labels and additions.
Only the record becomes a new standalone strict private transport root; no old
Strategy/GeometryPlan variants or decoder bounds change. Derived caches use
canonical digest binding rather than Python numeric equality. Local linear-algebra
values have their proper units/finite checks, not the source-coordinate bound.

Singular/nonfinite/equation failures retain explicit failed records, missing NumPy
is environmental unavailable, and unrelated dependency/programming errors propagate.
Per-orbit coordinate-bound/nonfinite failures keep their label and empty additions
without losing other starts. All eight failed orbits cannot claim coordinates.
Saved-record auditing reassembles the system and measures the saved equation/orbit
formula with no NumPy solve or initializer constructor. The equation check retains
its declared tolerance; separate deterministic replay checks byte identity.

Successful scaffolds are **initialized-unvalidated**. `geometry_approved`,
`solver_ready`, `source_coverage_verified` and `md_ready` remain False. Initial
physical geometry/global-L findings are NOT yet measured; this is why no start
is handed to an optimizer or called a successful reconstruction/H parent. The
source-bound residue-name metadata adapter, initial audit, CycleSolvePlan/context
residuals, SciPy solve, independent raw/rounded validator, branch trace/selection
and 30-cell comparison remain pending. No scientific gate is closed by linear
algebra residuals or an artificially plausible-looking scaffold.

Synthetic fixture evidence retains **11 cases / 88 labelled starts**: all seven
PRO subsets and full PHE/TYR/TRP/explicit HIP graphs from reused synthetic inputs,
not 11 independent proteins. All return only initialized-unvalidated; the largest
equation residual is 1.11e-16 A^-1. Guarded saved readback passes with solve/start
constructors disabled, and a separate initializer-only replay has **12 byte-identical
files** (11 records plus environment/provenance metadata). No tracked-source R1
cell, R1 optimizer, held-out native extraction or RMSD comparison executed.

**49 new tests**, **178 focused**, **548 split boundaries**, and final full-fast
**4,112 passed** (three existing optional skips, 33 slow deselected). Ruff and
scoped/source-bound strict typing pass 48/49 files; ambient retains the same
814 errors with no new/removed lines. Small accounting erratum: the prior protocol
summary said 19 metadata tests, but the actual count is **18**; its 100 combined
passes are unchanged. Current full-fast is 4,045 R0 + 18 protocol + 49 initializer.

Guarded R0/WP2Q readbacks still match existing artifacts without overwrites. Historical
14 source/25 artifact pins and all 525 scientific replay pairs across 16 arms are
verified without rerunning old scientific trials. Additional root `.DS_Store` Finder
sidecars are preserved, individually hashed/disclosed and excluded ONLY from the
scientific replay count; unknown other extras still fail. The sole existing-source
delta is the initializer standalone root/import in the private codec. All old
scientific/production sources, fixtures, FF and dependencies are unchanged.

**Next at WP2R1A (audit slice below):** add a source-bound metadata adapter preserving actual residue names and
exact full-complex identities for the shared detector, independent initial geometry/
global-L audit, then the frozen solver plan/residuals/budgets/branches and raw/rounded
context/transport/global-L validator/trace/selection. Reuse/factor the existing
comparator's metadata-only global-L owner, never fake a passing legacy Candidate or
invent a second chirality rule. Complete nonleakage/rounding/tampering/failure tests
and freeze code/environment/check hashes BEFORE the 30-cell numerical cohort.
Do not alter frozen starts/settings/masks/thresholds to obtain passes. Full R1,
native/H/retained-complex qualification and public/default/production gates remain
open; old CD-only failures/native worsenings/altloc refusals/WP2F timeout remain.

## WP2R1B — source metadata and independent physical audit (2026-11-26)

User approved the next implementation slice. `cycle_source.py`, `cycle_audit.py`
and `metadata_chirality.py` add private source transport and measurement owners;
see [validation](chemical-reconstruction-cycle-audit-validation.json). The frozen
protocol/ledger are unchanged. Version stays 0.10.2. No R1 optimizer/cohort/native
score, public route/default/dependency/H/DatRecord/materialization/publication or
production/data-license enablement.

Source metadata authenticates the reopened original/prepared bytes, exact mask
projection, observations, literal residue names and removed-record digest. It
contains masked bytes, NOT the withheld atom records. A self-consistent DTO hash
alone is not source authentication: every independent measurement rebinds against
the external source. Protein parent names must agree via the existing canonical
variant map; this retains actual labels and explicit state, not charge inference.
Unknown/isolated chemistry is not turned into a protein-only input restriction.
Synthetic free-molecule and opaque/fractional context controls remain separate
from scientific qualification. Changing withheld coordinates in a synthetic input
does not change any physical measurements for the same supplied additions.

`assert_metadata_all_l` factors the comparator's metadata-only readback through
the existing `assert_all_l` detector/deadband. It creates no bonds, new coordinates,
reflect/rebuild/minimize or force field. Grouping chains, residues and atoms keeps
OpenMM contiguity without collapsing model/chain case/insertion/occurrence or
generated atoms supplied after observations. Actual source names preserve the
detector's existing skip semantics; a wrong protein-parent name cannot exploit
them. Unknown metadata elements are unmeasurable, missing OpenMM/NumPy unavailable;
neither can pass. Unexpected dependency/programming errors propagate.

The geometry owner measures EVERY R0 bond/angle, fixed-only terms and declared
constraints using existing scalar owners, not an objective residual or fabricated
GeometryPlan. All retained observations participate in severe-separation checks;
only declared 1-2/1-3 graph/covalent-link exclusions apply. Fractional/opaque context
is retained, never guessed bonded or cropped. Reports keep scalar findings, unique
sub-0.7 A pairs, minimum eligible separation and global-L status. These are not
vdW/MolProbity, energetic or full-complex qualification claims.

The pair audit independently checks raw and PDB-rounded geometry/global L, canonical
rounding transport and both frozen 8 A start-relative Euclidean movement caps.
A cap crossed only after rounding rejects, without clipping. Initial geometry
failure does NOT become an old passing-parent gate: artificial starts need to be
measured/retained, not geometry-passed, for a future R1 attempt. Conversely, passing
synthetic geometry cannot certify solver convergence/selection or an H parent.
All measurement roles retain constructor/MD/source-coverage approval False; R1A's
initializer status/readiness remains unchanged. Source/measurement/report budgets
are bounded, with no truncated context; explicit plan/trace budget admission remains
part of the pending numerical slice.

The existing comparator changes ONLY `audit_seeded_baseline` to call the shared
metadata helper. Every other comparator function AST, including its raw seeded
PDBFixer constructor, is unchanged. The separately generated
[inventory amendment](../research/pdbfixer-usage-inventory-metadata-chirality.json)
preserves all old inventory files and use semantics (12 constructors/10 seeded
rebuilds/28 methods); tests explicitly check current bindings and historical scope.
The private codec gains three standalone roots/imports only; old strategies,
GeometryPlan variants, parser limits and old decoding behavior are unchanged.

**49 new audit tests + one inventory test**, **262 focused**, **598 boundaries**,
and full-fast **4,162 passed** (three existing optional skips, 33 slow deselected).
Ruff passes; scoped/source-bound strict typing pass 51/52 files. Ambient remains
the same 814 errors, with no new/removed diagnostics. No GUI-dependency state or
WP2F timeout is relabelled green by these checks.

Retained synthetic evidence covers 11 cases and all **88** artificial starts:
only **3/88** meet declared geometry/global L (PRO-CB branch 0, PRO-CD branches 6/7);
all 85 initial failures remain visible. Eleven known synthetic witness raw/rounded
pairs pass their measurement checks; these are NOT generated R1 solver results or
independent proteins. Guarded saved readback passes with initializer/linear solve/
old constructors/optimizer disabled; 23 input/evidence/environment replay files
match byte-for-byte. No tracked-source R1 cell or native scoring executed.

Guarded R0/WP2Q/comparator readback matches old evidence without overwrites after
factoring. Historical 14 unchanged source/40 artifact pins and all 525 scientific
replay pairs across 16 arms are verified. The 24 root Finder `.DS_Store` sidecars
are retained and disclosed, not counted as scientific files. Explicit existing
source deltas are the pure comparator factoring, codec registration and inventory
regression amendment, not a silent historical hash replacement.

**Next at WP2R1B (numerical slice below):** implement frozen CycleSolvePlan, fixed per-branch context pair vector and
far-pair proof, normalized residuals, SciPy TRF/call budgets, complete eight-branch
failure/convergence traces, objective/movement/index selection and independent saved
result readback. Optimizer inputs must contain only problem/starts/masked metadata,
never the complete prepared source or witness coordinates; external source-byte
authentication belongs to the independent audit/control layer. Keep solver success,
geometry, source coverage and MD readiness distinct. Complete synthetic/nonleakage/
budget/trace/transport tests and freeze code/environment/check hashes BEFORE the
30-cell cohort. Do not adjust frozen starts/weights/bounds/masks/states to win it.
H integration/publication and broad native/H/retained-complex/public/default/
dependency/production-license gates remain closed, with all historical negatives.

## WP2R1C — private joint numerical engine, synthetic tests only (2026-11-27)

User approved the solver/budget/trace/selection implementation after R1B. Four
separate owners now exist: `cycle_solve_plan.py`, `cycle_residuals.py`,
`cycle_solver.py`, `cycle_solver_audit.py`. See
[validation](chemical-reconstruction-cycle-solver-validation.json) for final code,
artifact/runtime/JUnit hashes, refusal accounting and gates. Protocol/ledger remain
byte-identical to **26dd7ed**; version remains 0.10.2. No new dependency, public
route/default, H/DatRecord/materialization/publication or production/license change.

The external compiler authenticates original bytes and independently measures all
eight initial starts. The retained numerical plan contains ONLY problem/initializer/
masked metadata/initial reports/settings/context proofs, not complete prepared
bytes, withheld records, native scores, external candidates or random seeds. All
generated variables are solved jointly, including separate missing islands; no
PRO/CD placement rule or independent span fit. Initial geometry failure is retained,
NOT a passing-parent gate. Environment/unmeasurable initial audits have explicit
preflight error codes; they are not chemical infeasibility claims.

Per-branch context vectors keep all eligible generated/generated pairs and all
generated/observed pairs not strictly proven farther than 8+0.7 A from the own
start. Canonical index pairs bind to exact identity order; a SHA256 stream of
canonical row digests binds omitted far-pair count/minimum. Exclusions are the
same declared graph/link 1-2/1-3 rules; no guessed opaque bonds or source crop.
Over-65,536 scalar vectors refuse without usable truncated pairs. Existing metadata
total/JSON byte-node-depth budgets are admitted explicitly, not loosened.

Residuals implement every frozen normalized metric/constraint/context term,
including fixed-only constants, signed plane distances, ordered stereo and both
finite exclusion bounds. SciPy TRF uses the exact frozen tolerances/settings,
600 nfev, one call per initialized branch and 50,000 optimizer residual evaluations.
The blocked 50,001st callback is counted but NOT evaluated; initial/final external
measurements have a separate counter. Budget checking precedes nonfinite-vector
classification even at that combined boundary. No reflection, minimization,
regularizer, robust reweighting, fallback, seed, retry or first-success stop.

Every branch records its plan/start binding, status/reason, returned vector,
solver message/status/nfev/njev, raw/rounded additions, initial/final residuals,
counters and last finite PARTIAL evaluation. Partial snapshots are diagnostics,
not proposals/native scores. Missing declared numerical dependencies are unavailable.
Unexpected errors propagate as CycleExecutionAborted with prefix/current evidence;
an optional on_branch sink can durably retain each completed branch. Unrun attempts
are not fabricated. Driver-level interruption orchestration remains a later gate.

Independent readback reopens original source bytes, recomputes source/plan/initial
audits/pair proofs, checks displacement/rounding/objective/counter consistency, then
uses R1B's full-context raw/rounded/global-L/movement checker. It invokes no
initializer, direct linear solve, materializer or optimizer. Counters are observed
runtime metadata, NOT proof of the optimizer's internal trajectory; trusted code/
artifact hashes bind that evidence, and physical acceptance is independent of it.
Selection occurs ONLY here, across complete solver-success AND geometry-passing
branches, with `(raw squared residual, raw max movement, branch index)` ordering.
No native reranking. Even selection is private declared-heavy-geometry-only:
H-parent/source-coverage/native/MD/public approval remains false.

Retained final synthetic controls exercise PRO CD, noncontiguous CB/CD and complete
CB/CG/CD masks: **24/24** real SciPy returns converge and pass independent pair
geometry; selected zero-based branches are 4/7/1. Optimizer callback counts range
24–235. These are reused synthetic original-authority observations, NOT real-source
v2 planar-port cases, independent proteins, native comparisons or repair of the two
old real-source CD-only failures. Witness coordinates are discarded before numerical
dispatch; no tracked R1 cell or native extraction/scoring executed. Preflight code/
environment pins precede retained execution. Constructor/optimizer-free saved
readback passes; **38** numerical replay files are byte-identical on this environment.

**45 new tests**, **307 focused**, **643 split boundaries** and final full-fast
**4,207 passed** (three existing optional skips, 33 slow deselected). Ruff passes; scoped/
source-bound strict typing pass 55/56 files. Ambient retains the same 814 errors
without new/removed lines. Earlier *-01 evidence predates the final combined budget/
nonfinite guard and is retained as superseded; 37 positive output files are unchanged
between *-01 and *-02, with correctly different preflight code pins. No numerical
setting, physical threshold, source mask or state changed to obtain a pass.

Historical 21 current source pins, six explicitly retained historical source pins
and 55 artifact pins verify, with all 525 scientific replay pairs across 16 arms
unchanged. Guarded R0/WP2Q/comparator readback still matches without overwrites.
Finder sidecars remain preserved/disclosed. The ONLY existing scientific source
delta is three standalone private codec roots/imports; old Strategy/VARIANTS/
parser limits, all other science/fixture/FF/dependency owners and inventories remain
unchanged. Historical negatives/native worsenings/altloc refusals/WP2F timeout and
GUI dependency state stay visible, not converted to green by this bounded engine.

**Next:** implement the frozen 30-cell source/mask three-arm driver, exact original/
prepared/masked transport, unchanged PRO incoming-type/v2-port authority and explicit
PHE/TYR/TRP state adapters. Keep 1CRN's absent TRP and all refusals/unavailable cases
in the denominator. Attempt new R1, original proposal and separate seeded-PDBFixer
arms independently. Persist branch/abort evidence and arrange suitable orchestration
limits. Freeze final runner/code/environment/test hashes BEFORE scientific execution;
extract native references ONLY after all available arms/branches for a cell return.
Do not rerank starts, change masks/thresholds or discard failed evidence to win.
Native/H/full-complex qualification, H integration/publication and public/default/
dependency/production/data-license gates remain separate and closed.

## WP2R1D — comparative runner implementation, no cohort execution (2026-11-30)

User approved the runner continuation after R1C. The private driver is
`scripts/chemical_reconstruction_cycle_runner.py`; see its
[validation record](chemical-reconstruction-cycle-runner-validation.json) for code,
test/evidence hashes, scope and remaining gates. It enumerates the frozen 21 PRO
and nine aromatic cells, including absent 1CRN TRP in the 30-cell denominator.
Source preparation refuses a naturally incomplete target rather than enlarging its
literal mask. PRO reuses the unchanged R0 incoming-type/v2-port adapter and checks
request digests; PHE/TYR/TRP use original explicit-state authority without inventing
a PRO port. Metadata-only adapter tests cover all four parents and absent TRP.

Preflight seals frozen authority/source/protocol/ledger pins, current checkout
scientific Python plus research driver/test code, runtime/resource state and
nonempty passing JUnit hashes. Verification precedes new output reservation.
Original/prepared/masked bytes and selection/preparation/authority/probe/proof
records remain external evidence. Numerical construction receives only the sealed
problem/starts/masked metadata, not complete source/native coordinates.

All available R1/original/seeded-PDBFixer arms execute independently. Expected
refusals/unavailable dependencies do not suppress other arms. Unexpected errors
abort, not chemical-reject. Reference extraction follows all three arm-return
journal events; common measurement-only scores retain raw/rounded complete branch
and selected/original/template outcomes. No native reranking, H, old projector or
public structure materialization. Paired summaries separate raw and rounded,
enumerate available/excluded/worsened IDs and every R1-minus-comparator RMSD delta.
These are descriptive dependent observations from three known systems, not
independent proteins/trials, statistical superiority or general qualification.

Exclusive fsynced writes retain branches, ordered events and partial numerical
evidence. KeyboardInterrupt inside a numerical branch or persistence callback now
carries a CycleExecutionAborted prefix. The independent auditor accepts a strictly
empty first-evaluation abort without inventing objective values. SIGTERM maps to
KeyboardInterrupt at the runner boundary. Interrupted-run evidence lists all
declared cells, including unexecuted ones; an existing/crash-left root is never
adopted or resumed. Uncatchable process death/storage failure cannot promise a new
abort summary; previously durable files remain partial, not completed results.

Atomic no-replace `complete.json`, not directory existence, establishes readiness.
Readback requires exact member hashes and source/preflight bindings, independently
reaudits saved plans/proofs/candidates/template transport/geometry, checks event
ordering before reference readback and recomputes common measurements. It never
calls the initializer, optimizer, original proposer or PDBFixer constructor.
Symlinks fail closed; Finder `.DS_Store` alone is excluded from scientific members.
Execution counters and exception text remain pinned execution evidence, not a
reproduced optimizer trajectory or independently reconstructed exception.

**19 new runner tests**, **326 focused** and **662 split-boundary tests** pass,
including synthetic complete/incomplete orchestration and constructor-free saved
readback. Full-fast: **4,226 passed**, three existing optional skips and 33 slow
deselected. Final preflight is sealed/reverified at
`tmp/chemical-reconstruction-cycle-runner-v1/final-preflight-01.json` (276 code pins,
three passing JUnit reports); scientific execution remains false.
Ruff passes. Scientific scoped/source-bound strict typing pass 55/56 files;
the legacy-style driver is not claimed strict-typed. Ambient still has the same
814 diagnostics, with zero new/removed lines. Prior validation source/artifact pins,
525 scientific replay pairs and three saved R1 synthetic readbacks verify without
constructors/resampling. Historical failures are not repaired or reclassified.

Example invocation from the checkout with its scientific interpreter and
`PYTHONPATH=src:.` (paths must be new and project-owned):

```bash
python scripts/chemical_reconstruction_cycle_runner.py --preflight tmp/r1-preflight.json --junit tmp/passing-tests.xml
python scripts/chemical_reconstruction_cycle_runner.py --run tmp/r1-new-cohort --snapshot tmp/r1-preflight.json
python scripts/chemical_reconstruction_cycle_runner.py --readback tmp/r1-new-cohort
python scripts/chemical_reconstruction_cycle_runner.py --summary tmp/r1-new-cohort
```

The example is NOT evidence these scientific commands ran. Final preflight must
match actual code/runtime/tests; any changed input/code requires a new snapshot.
Do not adopt an old root, resume a partial run, tune masks/states/settings/thresholds
to win, count unavailable arms as chemical failures or present rejected/partial
structures as successful outputs. Native/H/full-complex qualification and all
public/default/dependency/production/data-license gates remain separate and closed.

## First real cohort attempt — aborted adapter compatibility (2026-11-30)

After explicit user approval, runner **b6be0ae** verified the final preflight and
reserved `tmp/chemical-reconstruction-cycle-solver-v1/cohort-01` exclusively. The
background execution had no short outer timeout. `1TIM-PRO-CD` completed all three
arms and delayed scoring. `1TIM-PRO-CG` then aborted in the unchanged R0 adapter:
`planar-port-needs-real-fixed-incoming-link-and-generated-distal`. This is a runner
compatibility error, NOT a chemical failure or optimizer result. The full 30-cell
attempt remains incomplete: one measured, one aborted, 28 unexecuted, with no
`complete.json`. Do not adopt/resume/overwrite this root or describe it as a cohort
comparison. The earlier implementation validation/preflight are historical facts,
not evidence that this scientific execution succeeded.

A subsequent constructor-disabled partial audit reauthenticated the first cell's
source/plans/branches/candidates/template transport, event order, reference and
common measurements without altering its bytes or resampling. A separate
metadata-only inventory of all 30 frozen cells found 20 source-admitted entries,
nine identical fixed-CD planar-port exceptions and the declared absent 1CRN TRP.
These metadata counts are not geometry passes or chemical infeasibility findings.
The narrow real-source runner tests had covered the PRO CD mask, not all seven
subsets; synthetic orchestration did not exercise that compatibility boundary.

The immutable [attempt record](chemical-reconstruction-cycle-cohort-attempt-01.json)
binds logs, complete declared-cell abort accounting and partial-audit/inventory
hashes. No constructor policy, mask, source/state, metric/threshold or primitive
gate changed after viewing the partial result. No complete-cohort paired summary
or initializer-only replay was run. Before another numerical cohort: review the
existing fixed-CD restriction in metadata-only work, prospectively decide compatible
port/admission semantics and add all-seven-mask source tests. Do not simply drop
the nine cells or port constraints, enlarge masks or relabel their ValueError as
chemical rejection. Any future repeat of the first measured cell must be explicit,
not counted as new independent evidence. All scientific/public/production gates
remain separate and unopened by this incomplete attempt.

## Fixed-CD compatibility — metadata only (2026-11-30)

User approved metadata-only review and a compatible adapter, explicitly without a
new scientific execution. The separate
[admission amendment](chemical-reconstruction-fixed-distal-amendment-v1.md) was
committed prospectively as **02978ee**, before implementation. It does not rewrite
the **26dd7ed** protocol/ledger, old failure records or the first partial cohort.
See [implementation validation](chemical-reconstruction-fixed-distal-validation.json)
for final source/test/evidence hashes and remaining gates.

`planar_port.py` now has a distinct `fixed_distal_planar_port_constraints` route:
exact source-proven v2 declaration, observed/fixed incoming C/N/CA/CD, occupancy one,
angstrom units, directed authoritative identity/state/type/chemistry and real C–N
link. It shares chemistry validation and the scalar-term owner with the old helper.
The old `planar_port_constraints` generated-CD gate, errors and exact constraints
remain unchanged. No permissive flag or fake generated ownership was added; v1
caller declarations cannot enter the fixed route. Both routes retain exactly five
ordered terms/labels/bounds. For observed CD, ALL five are fixed-only and remain
enforced, even when contradictory.

`scripts/chemical_reconstruction_fixed_distal_controls.py` reuses the existing
source binding, byte audit, invariant incoming-type proof and pinned parameters.
The runner routes only PRO masks omitting CD through it and records explicit
`source-proven-fixed-distal-v1` provenance. Generated-CD masks continue through the
unchanged R0 source adapter. No observed coordinates/occupancy, ownership, mask,
source records/links or chemistry state changes. New preflight metadata explicitly
binds the amendment hash; the old final snapshot remains retained but stale, not
rewritten or reused. No new execution-ready snapshot is published by this task.

Constructor-disabled metadata inventory: **29 source-bound**, one declared absent
1CRN TRP; **23 planned-contract-only**, **six refused** for
`cycle-source-admission:fixed-constraint-conflict`. The six are CG, CB and CB/CG
subsets on each of 1TIM and 1CRN. Of the nine fixed-CD cells, three plan and six
refuse. These are fixed-source constraints, not a goal to retune. Do not omit their
terms, move CD or convert them into geometry successes. The counts describe source/
constraint planning ONLY: no new starts, optimizer/cohort proposals, native scores,
source-coverage, H-parent or MD qualification.

**35 new tests** include all seven literal PRO subsets on all three systems with
constructor/reference guards, old gate/output regressions, explicit five-term
semantics, wrong declaration/source/ownership/identity/type/link guards, fixed
conflict retention and stale preflight checks. **417 focused**, **697 split
boundaries**, **4,261 full-fast passed**, three existing optional skips and 33 slow
deselected. Existing synthetic numerical unit tests are not new tracked-source
scientific samples. Scoped/source-bound strict mypy pass 55/56 scientific files;
ambient remains exactly 814 errors with no new/removed lines. The legacy-style
research scripts are not claimed strict-typed.

All 525 old scientific replay pairs, prior validation source/artifact pins and
three saved R1 synthetic audits remain intact without resampling. Guarded R0/WP2Q/
comparator readback also passes without overwrite after term factoring. The
original cohort-01 and its partial audit hashes remain unchanged. Its one measured
cell is still not a completed cohort. Full-cohort constructor-free readback,
initializer-only deterministic replay, native/template comparison and broader
scientific/public/production/data-license gates remain unexecuted/separate.

**Next, only after separate execution approval:** seal/reverify final amended
code/runtime/passing-test hashes, reserve a fresh exclusive root, explicitly label
the repeated first cell, retain all expected fixed refusals and perform independent
completion/readback. Never resume/adopt/overwrite cohort-01 or change numerical
settings, masks, state, source selection or thresholds to obtain passes.

## Complete amended R1 cohort — PRO-only gains, aromatic failure (2026-11-30)

User explicitly approved the complete run, independent saved readback, separate
initializer-only replay and descriptive comparison. At **8ac9ef1**, a fresh
preflight sealed/reverified 278 code hashes, the unchanged **26dd7ed** protocol/
ledger, fixed-distal amendment **02978ee**, environment/resource state and three
passing JUnit reports (417 focused, 697 boundaries, 4,261 fast passes). No scientific
code/settings/masks/state/thresholds changed during this execution. The new exclusive
root is `tmp/chemical-reconstruction-cycle-solver-v1/cohort-02`; see
[result/evidence record](chemical-reconstruction-cycle-cohort-results-v1.json).

All 30 declared cells are accounted for: **29 measured**, one enrolled absent
1CRN TRP. All available arms return before each reference extraction. Completion
binds **1,184 scientific files**. `cohort-01` was not resumed/adopted/overwritten;
the new execution declaration labels the repeated `1TIM-PRO-CD`, whose 44 cell
files match the earlier measured cell byte-for-byte. Historical nine comparator
repeats, nested masks, branches and same-system sites are dependent, not new
independent-protein evidence.

Constructor-free readback passed for all 30 cells with initializer/linear solve/
optimizer/original proposer/PDBFixer/materializers disabled, reauthenticating source,
authority/mask/plan/context proofs, statuses/branches/selection, geometry/global-L/
rounding/movement, journal order, exact references and common measurements. Its
first audit-only invocation hit the outer tool's 240-second timeout and produced
no result files; the empty directory/log remain. A fresh audit directory ran
without timeout and passed; **no scientific optimizer/cell was rerun** for that
audit retry. Separate initializer-only replay, with optimizer/comparators/reference
access disabled, reproduced **23/23 saved initializer records byte-for-byte**;
six fixed refusals and one absent cell had no initializer. Replay is not independent
sampling or the constructor-free audit. Old partial member hashes, 525 historical
scientific replay pairs and saved R1 synthetic readbacks remain intact.

R1: **15 selected-declared-geometry-only**, six unchanged fixed-constraint refusals,
eight complete but geometry-rejected aromatic cells and one absent. PRO selects
4/7 masks on 1TIM, 4/7 on 1CRN and 7/7 on 2CI2; the six CG/CB/CB-CG fixed-CD
refusals on 1TIM/1CRN remain `fixed-constraint-conflict`, not silently repaired.
PHE rejects 3/3, TYR 3/3 and TRP 2/2 available cells. All **184/184** labelled
SciPy branches return finite coordinates with success flags, but only **92/184**
pass independent selection gates. All raw/rounded branch C-alpha checks pass;
rejected branches still include bond/angle/stereo/severe-separation failures
(74 raw and 73 rounded severe-overlap pairs across branches). Numerical convergence
therefore does not establish physical geometry. The complete aromatic/fused-ring
experiment is negative on this cohort; a unique causal explanation is not proven.

Comparator own statuses differ from shared qualification: original reports 26
declared-plan passes and three rejections; seeded PDBFixer returns 27 proposed
transports and two global-L refusals (1TIM PHE and 2CI2 TYR), with complete rejected
coordinates retained for diagnostic scoring only. Under the SAME effective request,
common raw geometry passes are R1 selected 15/15 available, original 11/29 and
template 8/29; rounded template is 7/29. These different denominators/own gates must
not be presented as a uniform qualification leaderboard. Native-reference geometry
is diagnostic only: 13/29 pass the frozen common geometry; no source was removed
and no tolerance was relaxed to make native coordinates pass.

Paired exact-name fixed-frame RMSD has **15 available / 15 excluded cells** in every
phase/comparator comparison. The available set is PRO ONLY, conditional on R1
geometry selection; all eight aromatic failures, six refusals and absent TRP stay
explicitly excluded rather than converted into wins. Raw R1-minus-original median
is **-0.377909 A** (13 lower, two higher RMSDs); R1-minus-template is **-0.394014 A**
(15 lower). Rounded medians are **-0.378081/-0.393670 A**. Original worsenings are
2CI2 PRO CG (**+0.123013 A** raw, **+0.123201 A** rounded) and CB (**+0.011656 A**
raw, **+0.012480 A** rounded). All per-cell deltas, available/excluded/worsened IDs,
complete rejected-branch native scores, objectives/counters/movements and physical
findings remain in the bound report/traces. No native reranking, symmetry/name
permutation, coordinate fitting, fallback or post-hoc threshold tuning occurred.

**Next:** diagnose retained aromatic bond/angle/constraint/separation failures and
fixed-source-vs-authority conflicts without rerunning/tuning this cohort. Any changed
initializer, residual/solver/weights/caps/constraints or selection/source/mask/state
policy needs a prospectively declared separate follow-up before new numerical
trials. PRO improvements do not qualify the failed aromatic route. H-parent,
full-complex/native/MD/source-coverage qualification, public/default/dependency/
production/license replacement and main/release gates remain separate and closed.

## Read-only aromatic failure diagnosis — no new sampling (2026-11-30)

User approved inspecting saved failures, start differences and fixed observations,
not a new constructor or scientific rerun. The
[diagnosis record](chemical-reconstruction-aromatic-diagnosis-v1.json) binds two
private scalar-analysis tools and their evidence. The original completion/member
hashes, preflight and successful independent readback are authenticated before
measurement. Initializer/linear solvers/optimizer/proposers/PDBFixer/materializers
and new reference extraction are disabled. No fitted/perturbed/alternative atomic
pose, finite-difference gradient probe, new native score or changed acceptance
criterion is produced. Saved original/template/native coordinates serve ONLY as
post-hoc external witnesses; they never become starts or replacement R1 outputs.

All eight aromatic cells have only **CB–CA** as their generated/fixed graph boundary.
Saved harmonic RHS and solutions are zero in the CA-origin frame, so the base
scaffold collapses the entire sidechain before the frozen artificial orbit offsets.
This follows the declared algorithm, not a failed linear solve. The starts do not
constitute chemically diverse graph-embedded rings. This observation is consistent
with the repeated geometric outcomes but does not uniquely prove optimizer cause.

Graph-only chordless cycle ordering and signed-turn/crossing descriptors of the
saved points show, in BOTH raw and rounded phases:

- **PHE, 24/24 branches:** a nearly planar concave six-ring with inward CZ; typically
  CD1–CE1–CZ and CD2–CE2–CZ angles are about **79.36 degrees**, while CE1–CZ–CE2 is
  **153.18 degrees**, against roughly 120 +/-12 degrees. Most branches have no
  severe context overlap. The two PHE raw clashes are with external observed atoms,
  not a universal source-imposed cause of ring failure.
- **TYR, 24/24:** inward CZ plus two distorted OH outcomes: **13** CD1–OH overlaps
  near **0.30934 A**, **11** CG–OH near **0.28472 A**. These are generated/generated
  self-overlaps. Different starts reach different bad outcomes, not valid rings.
- **TRP, 16/16:** the five-ring CG–CD2 edge crosses CE2–NE1 in its nearly planar
  projection. CB–CZ3, CB–NE1 and CD1–CH2 self-overlap in every branch; CD1–CH2 is
  only **0.15074–0.15075 A**. The fused six-ring lacks the corresponding minority
  turn/crossing descriptor; failure is not adequately described as global D-C-alpha.

The maximum raw ring distance to its first cyclic triple plane is only about
**1.22e-6 A**. Planarity does not ensure a convex/noncrossing ring. These shape
descriptors explain retained findings; they do NOT add a new gate or qualify a
pose. Objective decomposition is dominated by generated-angle error (PHE about
31.66; TYR 33.95–84.86; TRP about 178.68 squared normalized residual), not fixed
floors (about 0.19–0.74). No fixed-only term fails among the 64 aromatic branches
in either phase. All stops are ftol/xtol or both, with **23–140 nfev**, not the
600-evaluation ceiling. No gradient/Hessian/trajectory intervention was run; true
stationarity, basin connectivity and unique causality are not established.

Independent R1 external-witness checks find **all eight saved original proposals**
passing raw/rounded full geometry, including global L. On all three PHE systems,
those saved witnesses also fit the frozen box AND movement cap for starts **0,1,6,7**
in both phases. Thus at least 12 labelled PHE branch boxes already contain passing
witnesses: immutable source incompatibility or a universally too-small box cannot
explain all PHE failures. TYR/TRP retained original witnesses fall outside every
own coordinate box; this neither proves box infeasibility nor that enlarging a
bound would solve the problem. TRP returned displacements also stay below the
coordinate ceiling. No comparator/native pose was used as conditioning or reranked
to rescue a failure.

Separate source-only diagnosis explains the six PRO refusals: all four port atoms
are observed/fixed, and the N/incoming-C/CA/CD plane has deviation **0.197977 A**
on 1TIM PRO2 and **0.237172 A** on 1CRN PRO5, versus frozen **0.05 A**. Each source
port is repeated across CG, CB and CB/CG masks; these are two observed conflicts,
not six independent chemistry failures. Other fixed constraints pass. New generated
sidechain atoms cannot correct that observed plane without violating immutability.
Do not repair/move CD, drop the plane, change state or relax tolerance to win.

**Next only if requested:** formulate a prospective, generic graph/cycle-embedding
and numerical-search study with independent convex/concave/fused-ring controls.
Separate initializer diversity, residual/acceptance behavior and box feasibility;
do not promise one proposed change will fix the current failures. Freeze any new
policy before new numerical trials; never tune/reuse this cohort or feed saved
comparator/native poses as starts. Existing PRO gains, aromatic failures and all
H/general/native/MD/public/default/dependency/production/license gates stay unchanged.

## Prospective topology-aware embedding plan — documentation only (2026-11-30)

User approved a separate prospective plan after the read-only diagnosis, not a
constructor implementation or new numerical run. See the
[roadmap/contract](chemical-reconstruction-topology-embedding-v1.md) and
[coordinate-free planned controls](chemical-reconstruction-topology-embedding-controls-v1.json).
No source code, tests, scientific policy, coordinates, numerical profile, native
cohort or qualification outcome changes in this planning slice. The control matrix
contains **10 symbolic graph specifications** and **14 future geometry-control
families**, not executed S0 tests or scientific passes. Documentation validation
checks graph inventory/cycle-rank/block arithmetic and references only.

The next implementation boundary is **S0 metadata-only**: reuse the exact
`CycleConstructionProblem`, authority/constraints/source identity and fixed/generated
ownership; inventory graph components/bridges/biconnected blocks/articulations,
true graph boundaries versus source-frame anchors and shared-variable aliases.
Enumerate bounded canonical rotation systems/darts/faces and explicit outer-face
alternatives with independent incidence/Euler proof. Use 4,096 rotation candidates
per block and 256 embedding/outer-face candidates per problem, retaining inherited
graph/generated/codec limits. A budget refusal is not proof of nonplanarity, and
an SSSR/chordless cycle list is not a face embedding. Global reversal must not erase
future stereochemical alternatives or collapse distinct atom identities.

The proposed numerical research family is oriented planar **bounded-face** metric
embedding under explicit chemical authority, not a PHE/TYR/TRP name rule. Saturated/
puckered rings must not be flattened; spiro/bridged topology can be inventoried
without pretending their placement is qualified. Fused faces share one variable per
atom/edge; only bounded faces have the declared convexity prior, not the exterior
fused boundary. Local turn signs alone do not exclude a star polygon, so later
independent shape audit must also check half-space convexity, nonadjacent edge
crossing, coincidence and face-interior overlap/containment. Planar drawing is not
chemical metric feasibility, and the research prior is not a new observation.

Before any numerical code, define a scalar/graph-only input view that does not expose
withheld/native source or ideal Cartesian poses; preserve external proof digests.
Intrinsic geometry, real observed-boundary placement/DOFs and joint search stay
separate. Never independently fit fused faces/islands or move known atoms onto a
plane; slightly nonplanar partial observations require an explicitly qualified
generated-only model or a retained unsupported status. A one-boundary ring is not
three-boundary merely because a source frame has three anchors.

Numerical seeds/formulation/solvers/margins/gauges/start counts/world-space domains/
movement/tolerances/budgets and exact synthetic coordinate inputs are deliberately
**not frozen by this document**. A new initializer with own-start bounds changes
the world-space search support: initializer-only causality needs a prospectively
domain-matched ablation or an explicit confounding caveat. Existing comparator/native
witnesses cannot become starts or define a favourable box. Independent convex,
concave, crossed, fused, partially observed, context, rounding and failure controls
must be numerically declared before any new coordinates; known cohort-02 replays
remain retrospective development evidence, not unseen validation.

**Next after implementation approval:** S0 pure metadata contract/compiler/proof
readback and tests only; do not add empty numerical DTOs, a public Strategy, new
native cohort, coordinate construction or widened parser limits merely to plan
topology. Then separately freeze the complete numerical profile before constructive
implementation and separately authorize scientific execution. All prior failures,
conditional PRO gains, source conflicts, ambient/dependency/timeout states and
H/public/default/dependency/production/license gates remain unchanged.

## S0 implemented — pure topology proof, no geometry (2026-11-30)

User explicitly approved S0 after **f199c5d**. The private owners are
`cycle_topology_graph.py`, `cycle_topology_plan.py` and
`cycle_topology_readback.py`; see [validation](chemical-reconstruction-topology-s0-validation.json)
for code/test/evidence hashes, exact scope and open gates. No native cohort, scalar
metric changes, intrinsic/placement/search DTOs, coordinate API, new dependency,
public Strategy/default, H integration or production/license capability was added.
The input remains an existing admitted `CycleConstructionProblem`; source byte
authentication stays with its existing external owner. S0 does not widen admission.

The compiler inventories complete heavy components/bridges/biconnected blocks/
articulations, cycle rank, unique node/block aliases and edge assignment. It binds
authority/source/observation/constraint/context/policy digests, generated islands,
directed attachments and true graph boundaries separately from observed frame
anchors. The saved metadata contains no ideal/observed Cartesian poses, starts or
references. Aromatic/full-block plane authority gives only a candidate family;
mixed authority and saturated PRO are unqualified rather than forcibly planar.
Shared cyclic articulations/complex face incidence retain placement diagnostics.

Plane proof enumerates canonical cyclic neighbour orders and complete dart/face
walks with genus-zero Euler/simple-face checks. It retains exact outer-face
alternatives and both future orientation tokens without atom-identity merging.
TRP's three outer-face candidates remain visible; only one has the simple edge-fused
bounded-face incidence diagnostic. This is NOT convexity, metric feasibility or
qualified source-frame placement. Every numerical/geometry/H/public approval flag
stays false, including for `planned-topology-only` status.

Budgets remain **4,096 rotation candidates/block** and **256 joint embedding/
outer-face choices/problem**, with inherited graph/generated/parser limits. Counts
are exact where complete; a blocked per-block candidate records a refusal/count
without a usable truncated list. Complete per-block proofs can remain diagnostic
when their product exceeds 256; no truncated joint alternatives are produced.
Graph-theoretic nonplanarity, resource refusal and chemical/placement qualification
are different states. K5's 7,776 raw rotations cause budget refusal, not a claimed
nonplanarity proof. K3,3 is exhaustively graph-nonplanar within budget.

Saved readback does not call compiler, inventory builder, enumeration producer,
coordinate constructors or numerical engines. It uses deletion-based connectivity,
bridge/articulation and block-biconnectivity checks, cycle-rank additivity/block-cut
forest maximality, edge partition/shared aliases and a separate recursive exhaustive
rotation readback with dart/face/orientation/outer-choice proofs. Source/digest/
boundary/authority/counter/cache tampering and strict numeric representation are
covered. Codec delta is ONE standalone metadata root/import, normalized byte-identical
to the old codec otherwise; no old variants/parser limits were changed.

**69 new tests**, all ten coordinate-free graph controls, **486 focused**,
**766 split boundaries** and **4,330 full-fast passed** (three existing optional
skips, 33 slow deselected). The 14 prospective geometry-control families are NOT
executed. Existing numerical unit tests in the suite are not new scientific samples.
Ruff and scientific scoped/source-bound mypy pass 58/59 files.

Ambient typing remains NOT GREEN: historical 814 diagnostics became **815** on the
current host. The extra untyped `writeGromacsTopolFiles` call in unchanged
`acpype_export.py:964` also appears with the old f199c5d codec supplied by mypy
`--shadow-file` and all three new S0 modules excluded. Full diagnostic multisets
are identical (zero S0 additions/removals). Do not call this an unchanged 814-error
pass or hide it with skip/ignore; the cause of historical/current drift is not
established and no unrelated source fix was made. The shadow evidence is retained.

Retrospective metadata controls reuse only the **23 saved admitted problem DTOs**
from cohort-02: eight aromatic `planned-topology-only`, 15 unqualified PRO, plus
seven explicit inherited no-problem entries (six fixed-source refusals and absent
TRP). No new source selection, native extraction, poses, optimizers or independent
samples. Compiler/engine-disabled readback passes; **25 metadata replay files**
are byte-identical. Prior six validation pin sets, all 525 historical scientific
replay pairs and three saved R1 synthetic readbacks verify without resampling.
Original cohort-01/02 and diagnostic evidence remain unchanged. Old numerical
preflights are historical/stale for changed code, not reused as new run permission.

**S0 next gate, now specified below:** S1's scalar-only numerical view, intrinsic
metric embedding, placement/search profile and exact prospective controls. S0
success does not prove a fix for the eight aromatic failures or qualify a
public/H/general route.

## S1 prospective freeze — specification only (2026-11-30)

After **cb38ab7**, user approved the separate numerical specification, not a
constructor implementation or numerical run. The [S1 profile](chemical-reconstruction-topology-s1-v1.md)
and [normative ledger](chemical-reconstruction-topology-s1-controls-v1.json) jointly
define the new hypothesis; disagreement blocks work pending prospective amendment.
R1 protocol **26dd7ed**, fixed-CD amendment **02978ee**, S0 plan **f199c5d** and
all retained outcomes remain unchanged. No code, coordinates, fixture-generator
calls, optimizer calls or new scientific tests/cohorts were added/executed in this
documentation step. Literal coordinates are audit-only INPUTS, not generated poses.

S1 chooses constrained intrinsic 2-D metric embedding, followed by a joint
rigid-ring/flexible-acyclic source placement. It seals ideal/native-free numerical
views, canonical exterior-polygon/uniform-Dirichlet scaffolds, proper gauges,
full bounded-face halfspaces and independent crossing/containment audits. Exterior
convexity is not imposed on final fused shapes. One SLSQP call/start uses the
specified finite-difference/options/callback/vector budgets, without retry or repair.
The source route admits one fully generated active planar cyclic block, all context
retained; partial observed rings, multiple active blocks and spiro/unsupported
bridged placement stay explicit unsupported profiles, not failed chemistry.

Every accepted raw intrinsic record receives eight labelled pose starts. Its rigid
ring and all flexible generated islands are solved jointly inside a common source-
frame **[-8,+8]^3 A cube**, not R1's own-start 8 A ball. All eligible context pairs
are included; no old far-pair shortcut. Independent raw/rounded physical/global-L/
shape/domain/transport and unchanged-observation checks govern selection, never
native RMSD. Shape prior, solver, body model, seeds and domain all differ from R1:
this is NOT an initializer-only causal comparison or a qualified aromatic fix.

The ledger specifies **five intrinsic scalar problems**, **five literal predicate
inputs**, **eight pinned synthetic source recipes** and **four transport/failure
recipes**, with exact masks/graphs/metrics/mutations/source-resource hashes and
deterministic expectation labels. All remain UNEXECUTED. Positive-design cases have
no promised optimizer pass rate; unsupported/failed labels remain in accounting.
Opaque chains D/d remain distinct, as do insertion codes and component occurrences.
Mutated requests get explicitly synthetic digest/origin bindings, not invented
original-PDB byte provenance. External comparator/native witnesses stay diagnostic.

**Next approval:** implement only the private scalar-view/admission/coverage/label
contracts and independent shape predicates first; no coordinate starts just to
test transport. Numerical stages and controls follow the profile's separate gates;
a retained scientific run needs explicit execution approval and exact new code/
profile/ledger/runtime/input/JUnit snapshot. This freeze is not such a snapshot.
Native S3 requires its own prospective source/mask/state/byte ledger. H-parent,
general/native/MD/public/default/dependency/production/data-license gates remain
closed; version 0.10.2, old failures, fixed-source conflicts, ambient 815/historical
814, optional dependencies and WP2F timeout stay visible. No release or main merge.

## S1 first slice — scalar contracts and predicates, no starts (2026-11-30)

User approved proceeding after **e351f8b**'s explicit offer of private scalar
views/admission/coverage and independent shape predicates WITHOUT start generation.
The [first-slice validation](chemical-reconstruction-topology-s1-contract-validation.json)
records scope, source/evidence pins, tests and limitations. Frozen profile/ledger
bytes, prior R1/S0 plans and all scientific failures are unchanged. This is not a
new numerical execution preflight or an amendment to the numerical algorithm.

Private owners are `cycle_s1_contract.py`, `cycle_s1_admission.py` and
`cycle_s1_shape.py`. Admission reauthenticates the existing original problem/S0
metadata and projects authoritative scalars outside any numerical kernel. Intrinsic
views contain no observed/ideal/withheld Cartesian points. Known observations,
declared links, exact generated identities, anchors and unassessed opaque context
are retained in a separate **S1SourceContext**, intentionally NOT SourcePlacementView:
there is no accepted intrinsic body, pose, starts or execution readiness.

One fully generated planar cyclic block is required; partial observed rings,
nonplanar PRO, shared/multiple active blocks and unsupported constraints are explicit
unsupported-profile outcomes, not infeasible chemistry. Labels preserve every S0
face/orientation choice, including TRP's four unsupported-face orientation labels.
Coverage retains all original metrics/constraints and every eligible generated/
generated or generated/observed pair, including far opaque context. There is no
R1 initializer-relative far-pair crop. Scalar units, original indices, constant/
dependent roles and future vector sizes are explicit; budget refusals expose no
truncated usable views. No numerical constraint/optimizer callback is implemented.

Independent shape predicates operate only on supplied points: full bounded-face
halfspaces, crossings/coincidence/adjacent overlap, vertex/segment margins,
containment/convex-interior overlap and exterior orientation. A separate authenticated
embedding wrapper checks S0 proof/node order. Neither predicate success nor scalar
admission means chemical geometry, global L chirality, source-bound rounded acceptance
or H-parent approval. All construction/geometry/H/source-coverage/MD/production/
numerical-execution flags remain false.

**47 new unit tests**, **533 focused** and **4,377 full-fast tests** pass (three
existing optional skips, 33 slow deselected). The five frozen literal predicate INPUTS are
exercised, not used as starts. Existing external source fixtures and sign-only
authority-frame mutation are test inputs, not new proposals; far D/d context,
multiple generated islands and constraint mutations are unit controls, not execution
of the eight frozen scientific source recipes. No intrinsic scaffold/start, direct
solve, optimizer or scientific/native cohort call. Compile/transport/readback pass
with coordinate engines/optimizer disabled. Saved scalar readback uses shared
projection recomputation and original problem/S0 audits; it is NOT an independent
numerical acceptance implementation. The independent shape owner has no constructor
or residual dependency. Codec changes only one standalone root/import; old variants
and parser limits remain unchanged.

Scoped/source-bound scientific strict mypy passes **61/62 files**. Ambient remains
**815**, identical to an e351f8b-codec/new-S1-modules-excluded shadow baseline with
zero added/removed diagnostics; historical 814 drift remains unexplained/visible.
No new skip, type ignore, dependency change or unrelated fix.

**Next approval:** implement the intrinsic-stage slice under the unchanged S1
profile/ledger, with its own tests and retained failures. Standalone geometric
scalar controls, scaffold/start generation, direct solves, metric SLSQP, accepted
intrinsic records, SourcePlacementView/rigid-flexible placement, source-bound
raw/rounded/global-L/transport acceptance and numeric publication remain absent.
Scientific control execution still requires explicit separate approval and a new
sealed code/runtime/profile/ledger/input/JUnit snapshot. No native cohort or broader
H/public/default/production/license qualification; version remains 0.10.2.

## S1 intrinsic mechanism — synthetic unit implementation, fused failures retained

After **91d7299**, user approved the intrinsic-stage implementation, with explicitly
labelled synthetic unit coordinates/SLSQP calls, NOT source placement or a scientific
control/native cohort. See [intrinsic validation](chemical-reconstruction-topology-s1-intrinsic-validation.json)
for exact source/evidence hashes and qualification limits. The frozen S1 profile/
ledger and prior contracts/results remain unchanged; no alternative seed/solver/
tolerance/domain amendment was made after observing a failed unit geometry.

Private owners are `cycle_s1_intrinsic_contract.py`,
`cycle_s1_intrinsic_geometry.py`, `cycle_s1_intrinsic.py` and
`cycle_s1_intrinsic_audit.py`. Synthetic geometric authority is explicitly distinct
from source-bound scalar input, with no fabricated chemical identities or source
admission. Source adapters only project already authenticated intrinsic scalar views;
their tests check identity/metric/vector counts WITHOUT constructing source starts.
One additional standalone result codec root/import preserves old limits/variants.

The mechanism builds exactly one canonical regular-exterior/uniform-Dirichlet
scaffold per supported S0 face/orientation; uses only proper intrinsic gauge,
retains variable a-b length and refuses invalid seed bounds without clipping.
One frozen SLSQP call/start uses declared metric/constraint/separation terms and
full bounded-face/vertex/nonincident-segment inequalities. Exterior convexity is
not a final constraint. It checks effective workers/relative-step options before
coordinates, counts objective AND inequality callbacks (including invalid/finite-
difference calls), blocks/counts 100,001st without evaluating it and enforces
65,536-scalar vector limits. No retry, alternate optimizer, repair or native input.

Independent raw/rounded scalar/shape/gauge/bounds audits, not `success` alone,
govern intrinsic_passed. All passing intrinsic labels remain unpruned; no lowest-
objective/native selector exists here. Saved readback verifies scaffold equations/
proper gauge, input/labels/rounding and independently remeasures geometry without
constructors, direct solve or optimizer. Stored optimizer vectors additionally use
shared arithmetic re-evaluation, NOT a second independent numerical implementation;
solver status/counters/failed-solve explanations remain telemetry, not trajectory
proof or demonstrated chemical infeasibility.

Exclusive private evidence roots retain complete-prefix and last-finite state on
RuntimeError/KeyboardInterrupt, with no silent resume/adoption. Durable no-replace
payloads and manifest-last hashes establish completion; directory existence or a
complete.json without its index is not readable completion. Unit-owned artifacts
are under `tmp/chemical-reconstruction-cycle-solver-v1/topology-s1-intrinsic/`.
These are private intrinsic traces, not PDB/public diffusion bundles or a scientific
execution snapshot. Full source-byte/admission/runtime qualification stays external.

**35 new unit tests**, **568 focused** and **4,412 full-fast** pass (three existing
optional skips, 33 slow deselected).
Scoped/source-bound strict typing passes **65/66 files**; ambient **815** exactly
matches the 91d7299-codec/new-intrinsic-modules-excluded shadow baseline, zero delta.
Old 814 drift, optional dependencies and earlier WP2F timeout remain visible.

**Crucial unit outcomes:** one retained invocation of the five scalar input
definitions has **18 labels**, **8 unsupported-face labels** and **10 actual SLSQP
calls**. Regular six/five pass raw/rounded in both orientations (**4 total passes**).
Fused five/six and six/six each retain both supported orientations with unsuccessful
solver status and raw/rounded **metric violations**; the inconsistent triangle also
rejects both orientations. Passing the implementation tests is NOT passing every
positive-designed geometry. No unit success-rate requirement was added, no failed
branch discarded and no profile tuning/retry used. Focused/full-suite repeats are
unit tests, not independent samples. Additional K4 singular/direct-solve and fault
probes are synthetic mechanism tests, not qualified chemical components.

**Next:** read-only diagnosis/review of the retained fused-unit failures and intrinsic
implementation before any prospective numerical amendment or placement work. Do not
generate new starts/retries merely to diagnose. A new scientific control run still
requires explicit approval and a sealed code/runtime/JUnit/input/profile/ledger
snapshot. SourcePlacementView, source-frame rigid/flexible starts/solver, full-context
source acceptance/global-L checks, source publication and native/H-parent/MD/public/
default/dependency/production/license qualification remain absent/unopened. No release
or main merge; version remains 0.10.2.

## Read-only fused-unit diagnosis — angular chart obstruction (2026-11-30)

User approved read-only diagnosis after **c6ab08e**, not new starts, direct solves,
optimizer calls, coordinate perturbations or a profile change. See the
[diagnosis record](chemical-reconstruction-intrinsic-fused-diagnosis-v1.json) for
the full proof, per-case measurements, scope limits and immutable evidence hashes.
Production code/tests, frozen S1 profile/ledger and prior validation/results remain
unchanged. No full pytest rerun: it would generate starts under read-only approval.

All five saved scalar cases and 18 labels remain in accounting, including the
eight unsupported fused-face labels. The four executed fused branches used correct
S0 outer candidate 2 and returned **status 8**, with 7–15 iterations and 100–384
objective+inequality calls: neither maxiter 600 nor callback ceiling 100,000 was
reached. These candidates have all nodes on the exterior, no interior solve and a
saved zero linear residual. This is not a singular-Dirichlet or work-budget failure.

Independent saved-point shape checks pass at seed/raw/rounded/last-finite checkpoints.
Raw separation/face-halfspace/vertex/nonincident-segment inequality groups have
positive minima; only metric rows are negative. No final exterior-convexity wall
exists in the code. Nevertheless, every retained fused checkpoint is in a convex
exterior-junction chart. Rounding cannot explain the raw failures. Shared edge 0–1
starts at **4.031/4.530 A** versus a 1.4 A target and remains **3.632/4.207 A** in
returned raw points; it accounts for most squared metric cost. Regular 5/6 and
inconsistent triangle retain their prior outcomes, not new independent samples.

**Analytic obstruction:** at either shared-edge endpoint, let A/B be the two bounded-
face angles and E the unsigned exterior-neighbour angle. In the observed open convex
chart, **A+B=E**. Frozen 5/6 bounds require A+B >=204 degrees but E <=144; 6/6
requires >=216 but <=132. The normalized lower-A/lower-B/upper-E rows sum identically
to **-5/-7**, and their analytic gradients sum to zero. Thus no displacement can make
all three EXACT analytic linearized rows nonnegative. This is a local certificate
from geometry/algebra, with no Jacobian/LP solver or perturbed point evaluations.
Both mirror tokens preserve the same unsigned angular chart; they do not diversify
this particular basin.

The desired target triples sum to 360 degrees (108+120+132 or 120+120+120), consistent
with the complementary **A+B+E=360** relation of a reflex exterior junction. This
does NOT prove every full-profile constraint feasible: no new feasible XYZ witness
or chart-transition path was constructed. Nor does it prove this obstruction is the
sole cause of status 8 or that SciPy's actual finite-difference/relaxed-QP/line-search
state satisfies an exact analytic certificate. Only counts and saved checkpoints
exist, not the full iterate/Jacobian/QP history; no whole-trajectory claim is allowed.
The inspected metric indexing/signs, all-neighbour angle coverage, free-length gauge,
bounded-face-only shape rows and SLSQP dispatch match the frozen formulation.

Diagnostic files are under
`tmp/chemical-reconstruction-cycle-solver-v1/intrinsic-fused-diagnosis-01/`, with a
separate byte-identical two-file arithmetic replay. Forty input members remain
unchanged; imports of numeric engines/initializers/generators are explicitly blocked.
This is saved-point readback, NOT an initializer replay or scientific execution
snapshot. Acceptance bounds were not loosened by diagnostic identity tolerances.

**Next approval:** design/freeze a separate prospective numerical amendment addressing
junction angular charts and feasibility before new trials. A generic scalar face/
metric-aware initializer or an explicitly specified feasibility-restoration/search
profile is a hypothesis, not an implemented/guaranteed fix. Do not silently remove
the exterior-neighbour angle, relax chemistry/shape thresholds, reuse native/ideal
Cartesian witnesses or overwrite S1 failures to obtain passes. Full trace
instrumentation/clarification, if needed, must also be explicit. Source placement,
scientific/native/H-parent/MD/public/default/dependency/production/license gates stay
closed; all old R1/S0/S1 outcomes, ambient/optional/timeout caveats and version
0.10.2 remain unchanged.

## FT1 prospective amendment — face-tree cyclic polygons (2026-12-01)

After **53316fa**, user approved a separate numerical amendment WITHOUT trials.
The [FT1 profile](chemical-reconstruction-intrinsic-face-tree-v1.md) and
[normative settings/control ledger](chemical-reconstruction-intrinsic-face-tree-controls-v1.json)
now specify one hypothesis: construct bounded faces as centre-inside cyclic polygons
from their OWN authoritative edge targets, then assemble them across an exact
face-dual TREE. No coordinate initializer, radius evaluation/bisection, optimizer,
direct solve, source fixture or pytest run occurred in this specification step.
Existing production code/tests, S1 v1 profile/ledger and every failed result remain
unchanged. This document is not numerical execution permission or an execution snapshot.

The intended initializer preserves exact shared vertex identity, opposite shared
darts and proper positive-similarity transports. Root and BFS order come only from
S0 canonical bounded faces. Every child must share exactly its parent edge endpoints
with the entire earlier assembly; no arbitrary spanning tree from a cyclic dual,
duplicate vertices, root/order search, child reflection, closure optimizer, averaging
or old convex-exterior fallback. Dual cycles/unsupported aliases remain explicitly
unsupported numerical families, not chemical infeasibility or new public restrictions.
The old scalar K4 direct-solve probe is a deliberate dual-cycle family negative.

Face radius uses one prescribed bracket and **64 fixed bisection rounds**, at most
**66 scalar F evaluations/face**, **924/label**, **29,568/work plan**; failed strict
polygon/minor-arc admission happens before points, with actual partial counts.
Centre-outside/on-edge cyclic polygons are a different family, not silently handled
by a major arc. Float/closure/edge-quality failures retain prefixes without retries.
Shared generated endpoints are mathematical assembly boundaries, not observations.
Global shape remains independently checked: opposite sides of each parent edge alone
do not rule out non-parent overlap. Junction chart values are diagnostics, not a
new concavity wall, constraint deletion or favourable-label selection.

All chemical metrics (including exterior-neighbour angles), weights, SLSQP settings,
variables, original exterior-based free-length gauge, L/P domain, shape/physical
tolerances and independent raw/rounded acceptance remain as S1 v1. A separate FT1
envelope must not be accepted by v1 readers. Trace plumbing additionally specifies
every bounded major-iteration x without extra objective/geometry evaluations, not a
claim to record the full FD/line-search/QP/Jacobian history. It has explicit per-line,
sidecar and owned-run byte limits, unchanged individual DTO parser limits, fsynced
prefixes and manifest-last/no-resume publication. New family/construction checks and
trace I/O prevent blanket initializer-only/matched-work or scope-equivalence claims.

The ledger contains **nine scalar inputs** (five unchanged known v1 definitions and
heterogeneous-edge fused 6/6, a three-face six-cycle tree, dual-cycle K4 and a
centre-outside triangle) plus **six failure/trace recipes**. All numerical outcomes
are UNEXECUTED and positive-designed controls have no required optimizer pass rate.
Pure existing S0 graph/face enumeration and independent metadata proof checks validate
all inputs without trigonometry/radius/coordinate/optimizer calls. The three-face
case retains all **8 S0 candidates / 16 orientation labels**, with only two labels
meeting the general tree-family rule; all K4 candidates are unsupported. This is
planning metadata, not a new native/chemical cohort, implementation or scientific pass.

**Next approval:** IMPLEMENTATION ONLY, starting with private FT1 family/tree
contracts and independent scalar/root/transport audit rules. Numerical initializer/
trace unit scope must then be explicit; retained scientific controls/comparisons,
source placement and native cohorts each need separate approval and a sealed new
code/input/runtime/profile/ledger/JUnit snapshot. Do not silently drop mandatory
angles, relax thresholds, overwrite old failures or start sampling because a profile
exists. H-parent/general/source/native/MD/public/default/dependency/production/license
gates, ambient 815/historical814, optional dependencies and WP2F timeout remain
visible; version 0.10.2, no release/main merge.

## FT1 first contract slice — no numerical starts (2026-12-01)

User approved the preceding first implementation offer. The frozen **9a322e1**
profile/ledger remain unchanged; see the separate
[contract validation](chemical-reconstruction-intrinsic-face-tree-contract-validation.json).
`cycle_ft1_contract.py` and `cycle_ft1_plan.py` now provide private, profile-bound
family/tree metadata: exhaustive S0 candidate/orientation accounting, exact
weak-dual tree (never a spanning-tree substitute), opposite shared darts,
lexicographic root, sorted-neighbour BFS, child-prefix aliases and complete
vertex/edge coverage. Directed edge targets, strict target-polygon inequality,
fixed bracket bounds and scalar overflow refusals are metadata, not root solves.
All readiness/geometry/production flags remain false.

`cycle_ft1_audit.py` independently checks saved trees using edge incidence and
unique tree paths, not the plan producer. PROVIDED radius evaluations and
transitions are audited without choosing missing radii; PROVIDED literal circle
points and child transforms are checked without generating points. Proper positive
similarity, exact shared endpoint reuse, prefix coverage, edge quality, orientation
and opposite parent/child sides are enforced. Partial or complete scalar checking
does not establish an accepted polygon/seed. Local transport checking does not
establish global assembly continuity, final exterior gauge or physical acceptance.
The two new codec roots are explicitly separate from v1 results; old variants and
byte/node/depth limits are unchanged. Original source-byte authentication remains
with its existing external owners.

**55 new tests**, **623 focused passes**, **4,467 full-fast passes** (three existing
optional skips, 33 slow deselected), scoped/source-bound strict mypy **68/69
files**, and source/new-test Ruff pass. Metadata tests cover all nine frozen input
definitions with construction disabled; literal audit tests cover strict decoding,
tampering and refused/partial scalar transcripts. No complete 64-step transcript
was generated or positively tested. Ambient mypy remains **815**, with identical
diagnostic multisets against the contemporaneous old-codec/FT1-excluded shadow.
Old numerical unit tests in regression suites are not FT1 scientific trials.

**Next gate:** obtain separate approval before numerical initializer/trace
implementation and unit execution. No FT1 radius solver, cyclic polygon generator,
assembly start, final gauge constructor, optimizer dispatch, trace writer, full
seed/result publication, source placement or scientific/native runner exists in
this slice. Scientific execution additionally requires explicit approval and a
fresh sealed snapshot. Preserve all earlier negative evidence and qualification,
H-parent, production, public/default, dependency, license, main and release gates.

## FT1 synthetic numerical implementation — fused success and three-face refusal

The private unit entry point `cycle_ft1_unit.run_ft1_unit` accepts only synthetic
scalar authority and exclusive evidence roots. See the [per-input results and
manifest hashes](chemical-reconstruction-intrinsic-face-tree-unit-results.json).
Across all 50 labels, ten SLSQP calls returned independently passing raw and
0.001 Å-rounded intrinsic geometry. These cover both signs on regular 5, regular
6, fused 5/6, fused 6/6 and heterogeneous 6/6. The regular fused seeds already
have the prescribed shared bond and junction angles before optimization. No
observations, protein coordinates or held-out accuracy measurements entered this
test. The ten major-iteration checkpoints are diagnostic records.

The other 40 labels remain accounted for: 26 unsupported bounded faces, eight
cyclic weak duals, two strict target-polygon refusals, two minor-arc refusals
and two global shape refusals. For the latter, float SAT on the saved three-face
tree reports a minimum projection overlap of `2.220446049250313e-16` across
shared edge 6–7. Exact rational projections of those *same binary64 coordinates*
give zero there, zero across the other shared edge and strict separation for the
nonadjacent pair. All other global shape predicates passed. The two labels are
still rejected under the frozen predicate; no tolerance, point or outcome was
changed. This diagnostic is not an alternative accepted branch.

**Decision before continuing:** a prospective revision can specify an exact
boundary-contact predicate with literal shared-edge, true-positive overlap and
non-parent-overlap controls before new unit runs. Keep the current FT1 and S1
profiles and failures reproducible. Source placement/comparison needs its own
scope and sealed snapshot; these intrinsic passes do not qualify aromatic
sidechain recovery in a retained complex.

## FT1 contact v2 — synthetic predicate results

The [prospective predicate and controls](chemical-reconstruction-ft1-contact-v2.md)
were committed at `3906fd1` before implementation. `cycle_ft1_contact_v2.py`
computes all separating-axis signs on an exact integer representation of the
supplied binary64 coordinates. No epsilon is used. On the hash-verified saved
three-face branches 12 and 13, only `disjoint_face_interiors` changes; both v2
shape audits pass. The original seed refusals remain in their FT1 manifests.
Literal controls distinguish a one-ULP overlap from a one-ULP gap, detect
containment and non-parent overlap, and preserve the other rejection criteria.
Ten new synthetic tests and 55 existing contract tests passed. No optimizer
call or protein trial was made for this revision. A numerical FT1 profile
using this predicate would be a separate experiment.

The subsequent [synthetic numerical comparison](chemical-reconstruction-ft1-contact-numerical-v2-results.md)
ran under the separate exact-contact profile. Both previously refused three-face
orientations passed at seed, solver return and 0.001 Å rounding. All other 48
branch records and iteration traces matched v1 byte-for-byte. The experiment
did not include source placement or protein reconstruction.

The [synthetic placement protocol](chemical-reconstruction-placement-synthetic-v1.md)
and [results](chemical-reconstruction-placement-synthetic-v1-results.md)
exercise two retained regular-six bodies with a flexible linker, three fixed
frame atoms and one opaque obstacle. Clear placement passed 14/16; the
analytically obstructed case passed 0/16, with unchanged matched starts and
observations. Chemical source placement, PDB cohorts and native comparisons
remain separate from these synthetic controls.

The [source input review](chemical-reconstruction-aromatic-placement-input-results.md)
now admits metadata for all eight available retrospective PHE/TYR/TRP masks.
It preserves the masked observations, complete scalar and pair coverage and
one rigid fused block per TRP. No source-specific body or placement was made.

### Private file-driver parity: backbone, terminal oxygen, edits and single-residue closure

`python -m scripts.reconstruct_missing_atoms input.pdb new-run --single-gaps
--whole-protein-ph 7` enables internal singleton closure. For example, on
1PGB with GLU15 deleted, the shared SEQRES placement identifies the absent
residue; the observed 14 and 16 anchors supply the peptide frame. A CCD
heavy template is placed, only its atoms are regularized, and the rounded
file is re-audited before the PDB/DatRecord pair is accepted. No original
GLU15 coordinates or PDBFixer proposal enter the fit. All nine heavy atoms
were restored, with C14–N15 and C15–N16 distances 1.330 and 1.329 Å;
whole-H readback created a 927-particle system. An independently selected
1UBQ LYS27 whole deletion also passed (9/9 heavy atoms; no whole-H trial).
Evidence under `tmp/chemical-reconstruction-cycle-solver-v1/`:
`prepare-parity-1PGB-01/gap/closure-02/`, `single-gap-transfer-1UBQ-01/`.
No general loop closure claim: reject ambiguous placements, unavailable
residue numbers, explicit segment boundaries and longer internal gaps.

The same file entry point handles isolated missing N, CA, C or O using the
bounded singleton search, and OXT from a terminal carboxylate frame. The five
distinct 1PGB deletions passed PDB/DatRecord readback with unchanged observed
atom records. Multi-atom partial backbone loss is not qualified. Optional
`--mutate A:15:LYS` preserves the peptide backbone; `--standardize` uses
the installed PDBFixer substitution table, not its coordinate builder.
Externally linked mutation sites are refused. Tested 1PGB GLU15→LYS and a
controlled MSE1→MET conversion. `--strip-heterogens` removed sulfate and
water from 1CTF; with `--keep-water`, all 62 waters were retained and sulfate
was removed. These are private driver options, not changes to `prepare`.

**Partial multi-atom backbone masks (follow-up).** The private file driver
now fits CCD coordinates locally to nearby anchors, using the incoming peptide
plane to initialize missing N/CA. It jointly regularizes just the missing
heavy atoms at an internal site, with an angle-guarded retry for angle-only
refusals. The single-atom lattice route is unchanged. Check geometry before
and after rounding and again in the composed heavy file. Two identifiable
peptide flanks are required; missing disulfide-partner chemistry is not
inferred. Local failure is not proof of geometric impossibility.

Preselected masks: all six backbone pairs, all four backbone atoms, and
O plus one distal sidechain atom. Initial 1PGB GLU15 / 1UBQ LYS27 experiment:
10/16 passed, six 1PGB angle refusals. After adding the guarded retry, 16/16
passed with unchanged input atom records and exact `.dat` ownership. The
1PGB four-atom case also produced a 927-particle system. Additional 1TIM
GLN53: 8/8 local readbacks passed; 0/8 complete files published. An unrelated
missing OXT at A/HIS248 has a fixed C–O of 1.378 Å, outside the existing
terminal anchor range. No observations or audit tolerances were changed.
Retained results: `tmp/chemical-reconstruction-cycle-solver-v1/joint-backbone-01/`
and `joint-backbone-02/{results.json,1TIM-local-readback.json}` in the same root.

### Private file parity: canonical heavy atoms and retained ligands

The private driver (`python -m scripts.reconstruct_missing_atoms`) now accepts
the 20 canonical residue types on its heavy-only route (`--sidechain-only`;
declare `HIP` for damaged HIS). In frozen panel `01`, **186/186 damaged files**
passed with no PDBFixer proposal, zero local geometry findings on rounded
readback, unchanged observed atom records and exactly the masked identities in
the output `.dat`. These are repeated damage masks on a small set of residues.
The historical seeded PDBFixer returned coordinates on all 186 and passed the local criteria for
**71/186**; this comparison does not measure the full legacy prepare pipeline.
The first one-case-per-type run refused three files with dangling CONECT.
The 186-case run explicitly requested `--clean-conect`, which drops and
reports entire dangling/empty records. See `all20-file-parity-01/`,
`all20-file-parity-186/results.json` and `geometry-comparison-01.json` below
`tmp/chemical-reconstruction-cycle-solver-v1/`.

`--inspect` reports missing canonical atoms, SEQRES overhangs/internal gaps
and missing free-terminal oxygen without repairing the file. `--standardize`
consults site-specific MODRES. The mutation route uses existing deletion
and link cleanup; controlled 1PGB GLU15 deletion remained absent with
`--single-gaps`, and explicit LYN4 yielded a 926-particle system. In 1CRN
the missing CYS3 SG was placed against its declared CYS40 partner, retaining
three disulfides (642 particles); CYS3→ALA left two (643 particles). This
does not infer an absent partner. On natural 5J13 the heavy checkpoint again
completed 62 heavy atoms at 20 sites, but four real chain breaks prevented whole-file
protonation. The refused run has no accepted final pair (`parity-5J13-02/`).

For isolated organic components, supply `--ccd ID CIF SHA256`,
`--parametrize-ligands` and `--whole-protein-ph PH`. CCD specifies ligand
hydrogens and charge; protein pH does not select a ligand microspecies.
The accepted directory includes the GAFF 2.11 base and named ligand XML.
Readback checks exact atom names, bonds, individual RESP charges, severe
ligand contacts, H geometry and direct OpenMM system creation. Acetate plus
damaged LYS and 24 waters passed (934 particles). The initial 1STP biotin run
refused at VAL133 because SEQRES continues past the observed TER. Explicit
`--free-c-end A:133` models the observed fragment as a free carboxylate.
That choice gave a 2,028-particle system with 84 waters; another H placement
was refused for 0.979 Å overlap between SER45 HG and biotin H72. Both outcomes
are retained (`organic-system-BTN-fragment-01/`, `organic-system-BTN-final/`).
When such a contact is found, the driver can now locally minimize the
participating generated protein H only, before identical final readback.
An independent file comparison recovered every input atom record (455 for
acetate, 1,000 for the biotin fragment); the sets of new identities matched
the published `.dat` exactly (479 and 1,028, respectively).

Three further 1STP fragment runs (Python seeds 11, 23 and 37) each verified
one biotin in a 2,028-particle system (`organic-system-BTN-relax-{11,23,37}/`).
None had a severe ligand contact before local relaxation, so these repeats
did not exercise the generated-H repair branch. The final protein replay
(`all20-file-parity-final/results.json`) reproduced 186/186 geometry passes
with exact ownership and unchanged observations. The broader non-slow
reconstruction/nonprotein regression run passed 1,293 tests.

With explicit sulfate parameters, 1CTF O1/O2/O4 deletions passed geometry
and system creation; O3 was refused against retained context: **3/4 accepted,
one refusal** (`parity-sulfate-deletions-01/results.json`). Results do not
qualify arbitrary ligands, covalent PTMs, glycans, metal coordination or longer
peptide gaps. Public command integration is still pending.

### Opt-in `prepare` CLI integration (2026-12-05)

`dvbfixer prepare --backend chemical-reconstruction` now invokes the
checkout-backed driver for canonical heavy repair followed by whole-system
protonation and validation. See [usage and runtime requirements](../commands/prepare.md#chemical-reconstruction).
`legacy` is still the default; no ZBS, GUI or other PDBFixer consumer was
switched. A wheel installation ran the 1PGB control with a separately configured
checkout and a custom `--dat` path.

Matched `prepare` invocations (`--keep-water --atom-naming standard`) used the
same four inputs for both backends. The ACT reconstruction run additionally
received the pinned ligand CCD. Evidence: `tmp/chemical-reconstruction-cycle-solver-v1/public-prepare-02/{results,audit}.json`.
The first invocation attempt (`public-prepare-01/`) retained two incorrect
input paths and exposed a CLI boundary bug that treated the CCD as a structure
CIF. The repeated comparison used the original damage masks and corrected paths.

| Input and missing atoms | Chemical reconstruction | Legacy |
|---|---|---|
| 1PGB A/GLU15 C, O | geometry passed; 927 particles | geometry passed; 927 particles |
| 1UBQ A/LYS27 O, NZ | geometry passed; 1,405 particles | system built; local bond and angle findings |
| 1TIM A/GLN53 C, O | local repair passed; file refused at fixed A/HIS248 terminal geometry; no output pair | system built; GLN53 bond, angle and clash findings |
| Mixed 1PGB with two truncated LYS and acetate CH3 | geometry passed; 934 particles with reusable XML | both LYS passed; no ACT template for direct system creation |

**Reconstruction: three of four files published, five sites / 13 heavy atoms
restored in those files, one file refused, zero accepted files failing the
readback checks.** All three preserved observed atom records byte-for-byte
and had exactly the new atom identities in their `.dat`. Legacy published
four of four; two failed local protein geometry and a third required a
separate ligand parameterization step. The private 186-mask result above
measures heavy repair alone, not 186 complete `prepare` runs.

**Acetate SMILES follow-up.** On the same damaged mixed input,
`--backend legacy --smiles 'ACT=CC(=O)[O-]'` refused X/ACT1: its observed
heavy graph has C/O/O, with no methyl carbon. For the matched positive
control, only the CCD-repaired CH3 record and its C–C bond were inserted;
both damaged protein sites were left unchanged. Legacy then preserved all
four ligand heavy coordinates and added exactly three methyl H (none on
oxygen); all three appear in the `.dat`. Direct ff19SB/TIP3P system creation
still lacks an ACT template: SMILES specifies chemistry, not force-field
parameters. Chemical reconstruction explicitly rejects `--smiles`; its
accepted damaged-ACT case used CCD and GAFF2/RESP. The first legacy mismatch
wrote a partial PDB before rejecting. After moving the first PDB write past
SMILES validation, the repeat refused without writing either output.
Evidence: `public-prepare-smiles-01/` and `public-prepare-smiles-02/`.

**Observed terminal C–O versus generated OXT.** A moderately stretched fixed
C–O (>1.350 Å) now triggers a warning instead of preventing a proposal up
to the existing diagnose carbonyl outlier threshold (1.23 Å + 20%). Other
anchor, candidate-clash and readback checks still apply. In
`terminal-holdouts-01/`, 11 admitted terminal OXT holdouts across the frozen
fixture list passed (two sites excluded). The native C–O range was
1.220–1.273 Å. Median/max held-out displacement was 0.105/0.247 Å, unchanged
when each observed C–O was artificially stretched to 1.40 Å along its native
direction; all 11 controls at 1.50 Å refused. These tests establish directional
invariance, not empirical qualification of all long carbonyl geometries.
On the original 1TIM C/O damage, A/HIS248 now passed with a warning and the
observations fixed. The complete file still refused: the generated B/HIS248
OXT lay 2.278 Å from its observed CD2, below the unchanged 2.320 Å cutoff.

**Planar OXT fallback.** On a bisector clash, search the same 1.25 Å radius
in the CA/C/O plane in ascending 0.25° angular displacements. Apply the
existing heavy-angle tolerance (12°) to the ff19SB CA–C–O2 and O2–C–O2
references (117° and 126°); evaluate contacts at PDB precision. On exhaustion
report the best limiting atom, distance and cutoff. All 11 admitted terminal
holdouts kept the original bisector coordinates exactly. On 1TIM B/HIS248
the first passing offset was −3°: OXT–CD2 2.3214 Å, C–OXT 1.2501 Å,
CA–C–OXT 121.90°, O–C–OXT 115.85°. Independent heavy-checkpoint readback
found zero GLN53 findings, all 3,738 input atom records unchanged, and exactly
GLN53 C/O plus both terminal OXT atoms in the sidecar.
`terminal-planar-search-01/` retains the public run and three additional
unseeded repeats. All four passed heavy repair and built the 7,517-particle
system, but none published a complete file: rounded protein sibling-H
contacts failed at A154, A86, B130, and A48/A86 respectively. These failures
were outside the terminal sites and remain open.

**1TIM sibling-H follow-up.** A traced run (`1TIM-h-diagnosis-01/trace.json`)
isolated the failure before serialization. A86 HG22/HG23 were 1.496 Å apart
after `addHydrogens`; assigning new tripod slots to those two while reserving
the nearest slot to the fixed HG21 produced a *different* clash, HG21/HG23
at 1.116 Å. The one-heavy-neighbour, three-H repair now orients the tripod
about the parent–neighbour axis using the actual retained sibling direction.
It moves only flagged H. The 1.500 Å cutoff and rounded-output gate are unchanged.
Four fresh public runs on the same damaged input accepted 4/4. Independent
readback (`1TIM-h-azimuth-01/independent.json`) rebuilt four 7,517-particle
systems; each preserved all 3,738 observed atom records with exact ownership
of 3,779 additions. GLN53 passed its local audit; B248 OXT–CD2 remained
2.321 Å. Minimum sibling-H distances in the four files ranged from 1.504 to
1.512 Å. These runs resolve the observed 1TIM failure, not every H geometry.
