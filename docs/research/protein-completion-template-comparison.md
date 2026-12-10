# Matched branched controls: own reconstruction versus seeded PDBFixer

Status: **retrospective, case-specific scientific comparison**, not production
qualification. Follows the [paired kernel](protein-completion-branched.md),
[singleton source controls](protein-completion-anchored-source.md) and
[mixed evidence work](protein-completion-mixed-publication.md).

Continuation: a [48-mask rule-selected, own-success-unfiltered study](protein-completion-unfiltered.md)
now includes source refusals and an own failure. Its native-reference control
exposes a coarse 1–4 clash-gate limitation. The historical results below remain
unchanged; neither experiment establishes calibrated packing or public readiness.

## Design and environment

All **32 previously accepted own-source controls** were declared before comparator
execution: 16 paired masks and 16 observed-partner singleton masks on the existing
explicit 1UBQ A1–72, observed 1FR2 chain-A and 1A3N A1–59 ATOM projections.
This selection is **retrospective and conditioned on own-method success**, not a
blind prospective cohort or a representative sample of missing-atom chemistry.

Both arms receive identical complete masked source/context; withheld coordinates
enter only later reporting, never proposals or selection. Own accepted PDB bytes
were checked against the earlier retained controls. No occupancy rewrite, observed
motion, source repair, hydrogen placement or downstream refinement/reflection.

`scripts/branched_template_baseline.py` uses PDBFixer 1.12.0/OpenMM 8.5.2 on the
explicitly declared **Reference** platform. Preflight actually loads `soft.xml`,
checks required templates and pins all 30 stock template hashes plus the upstream
source and shared helper. The active scientific environment passed; no missing
resources were patched and no failed imports were disguised as science failures.

PDBFixer gap insertion is disabled. The ordinary production seeded helper owns
rebuild calls/seeds 1–5; an instance-local observation hook retains every returned
temporary topology/coordinate state and the helper log. It does not change the
builder, retry budget or coordinates. All 32 inputs introduced exactly one extra
terminal OXT in temporary topology; it is recorded but never inserted into the
diagnostic masked-atom PDB. No other extra heavy atoms were accepted.

This is a **heavy-coordinate reconstruction comparison**, not the full legacy
MODELLER/PDBFixer/PROPKA/Reduce/minimize pipeline. PDBFixer retains its internal
local optimization; there is no claim of equal compute/optimizer budgets. Reference
is a numerical research control, not a new production platform requirement.

## Common gate, distinct from a generator's sampling policy

`scripts/compare_branched_completion.py` applies the same bond/angle/volume/clash,
fixed-source, PDB rounding, global Cα/THR-Cβ and independent RDKit target-CIP checks
to both arms. It uses **measured χ**, not the own method's staggered-grid membership.
The internal research-only `measured_chi` switch does not alter public candidate
audits or source/cohort/evidence policies; an automated non-grid test checks this.

The common geometry gate is centred on the own prototype's declared illustrative
bond/angle values. It is **not an independent calibrated gold standard**, a
MolProbity qualification or a force-field energy criterion. The RDKit CIP checks
provide separate chemical stereo evidence; naming and geometric deadbands remain
explicit. VAL CB naming orientation is not a molecular R/S stereocentre.

All original source records are reinserted unchanged; template temporary observed
motion was at most **1.435×10⁻¹⁴ Å**. Every proposal is retained as diagnostic data,
including failures, rather than silently promoted to accepted output/publication.

## Results: feasibility and accuracy must be read separately

[Full evidence](protein-completion-template-comparison-evidence.json),
[corrected aggregate](protein-completion-template-comparison-summary-02.json),
raw files: `tmp/pdbfixer-research/template-comparison-01/`.

| Mask class | Own common passes | Seeded PDBFixer common passes |
|---|---:|---:|
| Paired branches, with/without CB | 16/16 | 6/16 |
| Singleton, fixed CB/partner | 16/16 | 9/16 |
| Total | **32/32** | **15/32** |

The own arm was selected from its prior accepted controls, so **32/32 is not new
independent success-rate evidence**. Exact-name raw generated-coordinate RMSD in
the unchanged frame, including diagnostic rejected proposals:

| Class | Own median | PDBFixer median | Own lower raw error |
|---|---:|---:|---:|
| Paired | 0.179 Å | 0.992 Å | 10/16 |
| Singleton | 0.085 Å | 0.379 Å | 13/16 |

Do not interpret rejected-proposal RMSD as accepted structure quality. On the
**same subset where both arms pass**, the tradeoff is different:

| Class | Shared subset | Own median | PDBFixer median | Own lower error |
|---|---:|---:|---:|---:|
| Paired | 6 | 0.164 Å | **0.107 Å** | 1/6 |
| Singleton | 9 | **0.069 Å** | 0.133 Å | 6/9 |

Thus PDBFixer is more accurate on **5/6 mutually passing paired cases**. The own
whole-sidechain 1A3N VAL1 remains poor: raw RMSD **1.865 Å** versus template
**1.227 Å**, but the template fails the common geometry/stereo gate. Earlier
1.864 Å refers to rounded own coordinates, not a changed/repaired result.
Scores are exact-name, not symmetry-minimized for VAL; no truth-based reranking.

### Same-chain geometry follow-up (2026-12-09)

`scripts/probe_paired_branch_consensus.py` replays the **paired distal masks
only**. It starts with the exact archived own proposal (verified by PDB byte
comparison), preserving CB even when that CB was generated. Other intact
VALs or THRs of the same type in the masked chain supply CB-centred N/CA
frames. Both named distal points must map within 1 Å of the initial proposal
to contribute; average their mapped positions with one copy of the initial
proposal. This is a private heavy-atom experiment, not public `prepare`.

| Retained series | Admitted paired masks | Original → consensus median RMSD (Å), all | Both methods pass: original / consensus / PDBFixer (Å) |
|---|---:|---:|---:|
| Initial | 16 | 0.179 → 0.169 | 6 masks: 0.164 / 0.108 / 0.107 |
| Separate unfiltered archive | 16 | 0.221 → 0.196 | 8 masks: 0.184 / 0.095 / 0.130 |

All 32 proposals passed the unchanged raw and rounded geometry, fixed-source
and stereo checks; eight paired 1DQJ masks retained their shared admission
refusals. Six initial poses improved, seven worsened, three had no donors.
Eight improved and eight worsened in the second series. The largest increase
in error was 0.196 Å (1A3N VAL1, CB observed). Median gains do not justify
unconditional use. The archives and their outcomes were already known;
overlapping masks at a site are not independent. For a candidate default,
test on new structures and address the per-site regressions first.

Replay: `python -m scripts.probe_paired_branch_consensus tmp/pdbfixer-research NEW_DIRECTORY`
from the scientific environment and source checkout. Per-mask proposals, scores,
donor counts, refusals and audits from this run: `tmp/paired-consensus-v1-replay/`.

### Does donor agreement predict a useful correction?

On nine additional deposited structures (first ATOM chain only), enroll the
first two VAL and THR sites when present, with and without observed CB.
Freeze every masked input before calculation. The rule declared before
execution requires three donors, maximum per-branch RMS spread about the
donor mean ≤0.20 Å, and the same raw and rounded geometry/stereo checks.
Only after all decisions are saved, score exact names on rounded PDB files.
The [per-mask data](branch-donor-agreement-2026-12-09.csv) include refusals.

Of 68 masks, 54 passed shared admission and baseline geometry; 14 were
refused (eight 1BTA source atom inventory, six 1BPI alternate/occupancy).
Of 54 raw consensus proposals, 53 passed geometry; the generated 2CI2 I:55
THR OG1 clashed with I:52 O. With geometry fallback alone the median RMSD
was 0.327 Å vs baseline 0.363 Å (26 better / 15 worse / 13 unchanged).
The additional agreement rule gave 0.339 Å (6 / 4 / 44). It selected ten
masks at five sites, including the worst regression (1CTF A:56 VAL, +0.170 Å).
Relative to geometry fallback alone the rule avoided 11 regressions at
the cost of 20 improvements. Agreement did not reliably identify gains;
the ten selected masks had median RMSD 0.196 → 0.229 Å. No default change.
Nested masks at a site are not independent. These are isolated chain
projections, not a public prepare test or a new PDBFixer comparison.
Replay with `python -m scripts.probe_branch_donor_agreement NEW_DIRECTORY`.

### Can contacts in the target pocket select the better pose?

On the previous nine structures and thirteen other RCSB depositions, freeze
the same two poses and compare each distal atom against observed heavy atoms of
other residues in the projected chain. Use the existing equal-depth 12–6 well
with summed element radii (`chemical_reconstruction_trp_packing.contact_terms`);
the control uses only its repulsive part. More negative change wins, with a
1e-10 numerical deadband and the unchanged candidate geometry gate. Both arms
default to the original pose on ties. No threshold fitting, hydrogen-bond term,
whole-protein refinement or use of the target's withheld coordinates in selection.

[SCWRL4](https://doi.org/10.1002/prot.22488) motivates distinguishing packing
from directional hydrogen bonding. [Word et al.](https://doi.org/10.1006/jmbi.1998.2400)
show why explicit H matters to contact interpretation. Neither algorithm is
implemented by this dimensionless score. In particular THR OG1 is not an
isotropic carbon-like group. Depositions in the transfer panel came from
three retained source collections; they are new to this selector, not
necessarily independent protein families. This tests single-chain ATOM
projections, not full solvent/ligand or crystal environments.

| Median exact-name RMSD, Å | Baseline | Any geometry-pass correction | Repulsion only | Attraction + repulsion |
|---|---:|---:|---:|---:|
| Previous 54 scored masks | 0.363 | 0.327 | 0.339 | 0.318 |
| Transfer 45 scored masks | 0.220 | 0.244 | 0.239 | 0.231 |

Transfer: 104 enrolled, 56 refused admission, three had no baseline proposal,
45 scored across six structures. Three of the 45 corrections failed geometry
and were never selected. Packing helped/hurt 12/8 times with 25 unchanged;
repulsion alone helped/hurt 12/9 times. The worst accepted regression for
either score was 0.114 Å. Descriptively, for VAL the full well helped/hurt
6/0 on transfer, for THR 6/8. Masks sharing a site are correlated. The
previous-panel median gain did not transfer: do not enable this selector.

[Per-mask choices, energy differences, RMSDs, refusals and input hashes](branch-contact-selection-2026-12-09.csv).
Run `python -m scripts.probe_branch_contact_selection NEW_DIRECTORY` with the
retained source PDBs. Full run: `tmp/branch-contact-selection-01/`.

### Site-disjoint VAL and THR polar controls

Enroll sites 3–6 of each type in file order in the same 22 depositions, one
distal mask per site with observed CB. None duplicates an earlier target.
Of 131 sites, 55 refused admission and five had no baseline proposal. For
THR, compare maximal polar-partner distance preference (2.4–3.5 Å window)
with the same preference weighted by donor-H-acceptor direction and
acceptor-side approach. OG1 can donate to backbone or sidechain carbonyls
with an optimally oriented virtual tetrahedral hydroxyl H, or accept from
a backbone NH with virtual H opposite the preceding carbonyl C→O direction.
This tests possible geometry, not observed proton placement, water-mediated
bonds, sidechain NH donors or a complete H-network model. Ties use the
unchanged packing selector; no rejected candidate is selected.

| Median exact-name RMSD, Å | Baseline | Geometry fallback alone | Packing | Polar distance | Polar direction |
|---|---:|---:|---:|---:|---:|
| 41 new VAL sites | 0.189 | 0.158 | 0.173 | – | – |
| 30 new THR sites | 0.268 | 0.229 | 0.233 | 0.222 | 0.266 |
| 48 earlier THR masks (not independent) | 0.245 | 0.282 | 0.254 | 0.257 | 0.253 |

VAL packing improved six sites but worsened eight (maximum +0.135 Å);
the earlier 6/0 result did not transfer. For new THR, direction corrected
one packing decision and spoiled three; for prior THR it corrected four
and spoiled five. These counts compare both feasible poses against withheld
coordinates after every selection is frozen. No production change.
See the [per-mask data](branch-polar-selection-2026-12-09.csv).
Replay: `python -m scripts.probe_branch_polar_selection tmp/branch-contact-selection-01 NEW_DIRECTORY`.

### Thirteen site-disjoint outliers: generation versus ranking

Select the 13 new sites where neither the baseline nor a feasible donor
correction achieved 0.5 Å exact-name RMSD. This is a retrospective failure
analysis, not a population success rate. With CB observed, replay all three
stock χ1 attempts, and separately add ±15° and ±30° to each. Keep measured-χ
raw and rounded audits, fixed observations, global stereo and RDKit controls.
Run the shared seeded PDBFixer helper on Reference on identical inputs.
Only after freezing proposals and gates, score against the withheld positions.

[Site table](branch-tail-comparison.csv); [per-pose metrics](branch-tail-pose-metrics.csv)
include both distal coordinate errors, CB bond-length errors, branch angle
errors, wrapped χ1 error and symmetry-minimized VAL RMSD. Best columns are
**oracles**, not automatic selections. Selected / best admissible standard /
best admissible expanded medians: 2.438 / 0.294 / 0.153 Å. Nine sites
already have an admissible standard pose within 0.5 Å; all thirteen have an
admissible expanded pose within 0.35 Å. PDBFixer produced five common passes,
seven geometry rejections and one scope refusal (1CSP rebuilt additional
nonterminal heavy atoms). Among the five passes, four beat the selected own
pose; 1LZT VAL109 does not, even allowing symmetric VAL names.

The withheld native control itself failed the unchanged gate on four sites:
1PGB THR16 CB–CG2 bond length, 1AKI THR89 OG1 to ASP87 OD1, 2LZM THR115
and 1LZT VAL109 CG2 to same-residue backbone C (1–4). Keep these diagnostic
flags separate from coordinate accuracy and do not adjust thresholds here.
No new selector or production geometry was enabled. Replay:
`python -m scripts.probe_branch_tail tmp/branch-polar-selection-01 NEW_DIRECTORY`;
full final evidence in `tmp/branch-tail-02/`.

### Input-only φ/ψ selection on held-out structures

The local research-only library ranks the existing feasible staggered families;
a separate arm replaces χ1 within that same family by its conditional mean,
falling back to the selected staggered pose if its raw/rounded audit fails.
Geometry, target CIP and observation checks are unchanged. Input backbone
angles require observed peptide neighbours. The first four VAL and THR sites
in first-chain projections of eight other depositions were enrolled without
screening outcomes (one distal mask per site). Separately replay the 13 known
outliers. This holds out depositions from the preceding panel, not homologous
families or structures used to derive the external library.

| Median exact-name RMSD, Å | Clearance | Family prior | Within-family mean |
|---|---:|---:|---:|
| Held: 31 evaluated sites / 57 enrolled | 0.248 | 0.182 | 0.181 |
| Previous 13 selected outliers | 2.438 | 0.324 | 0.342 |

Held: 24 shared admission refusals, one baseline refusal, one unavailable
backbone. Five structures contributed evaluated sites. Family ranking changed
five poses, all improved; χ1 error below 60° increased from 23 to 28.
The mean improved 21 and worsened ten relative to family ranking (largest
increase 0.053 Å). Among the outliers the mean worsened seven of thirteen
relative to ranking; family selection itself worsened two, notably 1LZT
VAL109 (baseline 0.572 → refined 2.801 Å). No mean proposal failed geometry.
On the 31 held comparisons PDBFixer had one common pass, 23 common-audit
failures, seven off-mask rebuild refusals. On the 13 outliers PDBFixer was
closer on four of its five common passes. These are private local coordinate
controls, not general PDBFixer accuracy or public `prepare` qualification.

The first query stopped on the old normalized-probability gate; a second
stopped on an interpolated weight above one. The final ordinal-only query
requires finite nonnegative weights and divides by their positive sum,
which preserves order; old query plans retain their original semantics.
No library probabilities, means or tables are distributed. Research-only
replay: `python -m scripts.probe_branch_backbone_selector NEW_DIRECTORY PYROSETTA_PYTHON`.
[Per-site results and refusals](branch-backbone-selection.csv); private
final evidence `tmp/branch-backbone-03/`. Public selection remains unchanged.

### Why the 1LZT Val109 family switch fails

The reference χ1 is −37.5° (1.97 Å triclinic lysozyme,
[structure report](https://doi.org/10.1107/S0108768189009183)). Clearance
selected −60° (0.572 Å); the conditional prior selected trans (2.748 Å,
still 1.589 Å with equivalent methyl naming). The discrepancy is present
before the within-well mean. Protein-only packing also prefers trans:
Asn113 and Arg112 outweigh the opposite contributions of Ala110, Glu35 and
Trp108. The omitted waters reverse this score: within 10 Å the trans-minus-
baseline differences are −0.56 for protein, +2.74 for waters (dimensionless).
These methyl–water distances are packing contacts, not hydrogen bonds.

P1 translations provide contradictory evidence rather than a clean rescue:
deposited CG2 is **1.952 Å** from Arg128 NH1 in the (+1,0,+1) image. Direct
inversion of the deposited SCALE matrix reproduces this distance. Both
sites have occupancy 1.0; this is a property of the deposited model, not a
clash generated by the reconstruction. No map fit or motion of observations
was performed. Two other hen lysozyme deposits, 1AKI and 1LZA, give χ1
+57.2° and +66.8° respectively at A:109 (different crystal/construct
contexts, not proof of a preferred solution-state pose).

On all 44 evaluated prior-run sites, keep the old pose unless the new
family improves inter-residue packing. The protein-only veto misses the
1LZT error and blocks four of five beneficial held-panel switches. An
exploratory follow-up adds all fully occupied nonalternate ASU HOH oxygens
to the masked-chain protein score, with no crystal translations. It retains
three of five held-panel gains, fixes the target and removes both damaging
tail switches, but also loses useful switches. Median exact-name RMSD:

| Same cases | Clearance | Prior | Protein veto | Protein + water veto |
|---|---:|---:|---:|---:|
| Held panel replay, 31 | 0.248 | 0.182 | 0.248 | 0.194 |
| Selected tail, 13 | 2.438 | 0.324 | 2.405 | 0.572 |

This is a post-hoc diagnostic on two families, not a causal explanation
of the physical rotamer or prospective validation of a water-aware selector.
[Per-site results](val109-environment-replay.csv) and [nearest contacts and
per-residue scores](val109-environment-contacts.json). Replay with
`python -m scripts.probe_val109_environment tmp/branch-backbone-03 NEW_DIRECTORY`.

### Public CLI: conditional ranking versus generating alternatives

The public chemical runner uses a different generator from the historical
private three-well kernel. With observed CB, its usual root set spans CA–CB,
excluding that rotor. A research checkout override instruments the existing
audited selection, without adding a public option. In separate paired arms,
omit CB **only from the torsion-root set**, keeping its coordinates fixed.
Only generated distal atoms may move. Compare current overlap ranking and
conditional-family ranking on this same pool; the latter retains the public
overlap tie-breaker within families. No conditional mean or water veto.

The first panel keeps the first eligible internal VAL and THR per deposition.
Separate follow-up freezes the second and third eligible sites. Use full PDB
files and retained waters; remove exactly the two distal atoms and associated
ANISOU records. Screen sequences against the earlier panels and each other
(BLOSUM62 local alignment, ≥30% identity covering ≥70% of the shorter
sequence); this operational screen does not prove evolutionary independence.
Five of eleven screened entries were excluded. On 36 masks from the six
remaining depositions, 18 chemical runs published, kept every observed atom
record, had exact `.dat` ownership, passed the target heavy/contact checks and
rebuilt an OpenMM system after rereading. On unchanged pools family ranking
changed no outputs at these 18 heavy targets: 17 had a single grid attempt,
one used joint-template fallback. One instrumentation mismatch on a prior
run was retained and replayed on identical input in a new directory.

| Median exact-name RMSD on the same 18 published cases (Å) | Current | CB axis, current ranking | CB axis, family prior |
|---|---:|---:|---:|
| VAL (9) | 2.515 | 0.739 | 0.833 |
| THR (9) | 2.402 | 0.359 | 0.303 |
| All | 2.466 | 0.495 | 0.613 |

Axis generation alone improved 12, worsened three, tied three. Family
ranking on this pool changed only three choices: 1ACF THR13 improved by
2.261 Å, 1KTE THR48 worsened by 2.196 Å, 2RN2 VAL65 worsened by 2.280 Å.
Preference of the retained protein + full-occupancy waters disagreed only
on 1KTE. Too few switches for flag calibration. Legacy published 36 pairs,
rebuilt 30 direct systems and had seven cases passing both local and
system checks. Five of those seven were closer than axis+prior. PDB-line
identity and ownership are separate columns, not inferred from system build.

All six 1PYP failures occur during backbone repair: both terminal ILE281
observations lack even CA and C. All six 1WIT targets retain measured H,
outside this heavy-only target contract. The six remaining original refusals
are 3CHY alternate states. In a separate matched replay, `altlocs --policy
occupancy` resolved seven residues (three tie warnings), then the chemical
route with supplied sulfate PRMTOP built six full 2,437-particle systems.
Median current/axis/axis+prior RMSD 2.540/0.286/0.286 Å. Legacy independent
stock-FF readback lacked sulfate; supplying the separately emitted SO4 XML
also enabled readback on the two first-panel legacy controls. Do not mix
this state/parameter choice with raw flags.

[Per-run evidence](public-branch-family-panel.csv), retained under
`tmp/public-branch-panel-{02,extra-01,retry-01,3chy-occupancy-01,extra-3chy-occupancy-01}`.
Replay with `python -m scripts.probe_public_branch_panel NEW_DIRECTORY PYROSETTA_PYTHON`
and, separately, `--additional-sites`. Five supplementary RCSB PDB files
(3CHY, 1ACF, 1KTE, 1WIT, 1EGL) live under `tmp/public-branch-supplement/`;
enrollment and results bind source hashes. This is checkout-backed private
research; no library tables or production conditional ranker are shipped.

## Stereo and seeded retry evidence

- Four template proposals fail the common **non-L-or-nearplanar Cα** gate. This
  is **not four confirmed D-Cα**: three have small positive volumes, one negative.
- Independent rounded RDKit labels confirm **one CA=R** and **nine THR CB=S**.
  Ten proposals fail the broader THR-Cβ R-or-nondegenerate gate; the additional
  case has no independent CB CIP assignment, not a confirmed tenth inversion.
- Two proposals fail VAL named-branch orientation. This does not make VAL CB a
  physical stereocentre and is not evidence of two D amino acids.
- The helper accepted its first returned state for 31 requests; 1FR2 THR11 whole
  sidechain retried all five seeds and retained a final D-Cα state with its
  explicit exhaustion warning. All five states/logs are retained. They are
  internal retries, **not five independent scientific samples**.

The helper's deadband/distance gate differs from the stricter research audit.
These findings do not establish a new causal stage or invalidate the production
legacy chirality safety net. Downstream reflect/guarded-minimize safeguards remain
essential and untouched. No production backend switch or dependency removal.

The first aggregate JSON is preserved historically but used ambiguous field names
that conflated nearplanarity with inversion. The corrected `summary-02` separately
reports gate failures and independent CIP counts; raw evidence was not rewritten.

## Reproduction and remaining work

```bash
# Use the intact scientific environment; missing assets are blockers, not skips.
PYTHONPATH=src:. python scripts/compare_branched_completion.py --paired tmp/pdbfixer-research/branched-source-01 --anchored tmp/pdbfixer-research/anchored-source-01 --output tmp/pdbfixer-research/new-template-comparison --summary tmp/pdbfixer-research/new-template-comparison.json
python scripts/summarize_branched_comparison.py --evidence tmp/pdbfixer-research/new-template-comparison.json --output tmp/pdbfixer-research/new-template-aggregate.json
PYTHONPATH=src python -m pytest tests/test_branched_template_comparison.py -q
```

Verification: **551 focused tests passed in 21.69 s**; seventeen-file package mypy
and targeted Ruff passed. Tests cover actual resource usability, fixed-observation
preservation, no staggered-grid penalty, retained seeded states, exact-name scores,
matched accepted-subset statistics and nearplanar-versus-inversion reporting.

Next: declare broader masks/structures **without filtering on own success**, add
independent calibrated geometry/packing metrics and a separately defined full
legacy/refinement comparator if needed. Do not infer broad template superiority,
own-method superiority, root-cause resolution, MD readiness or public replacement
qualification from this deliberately narrow matched-control study.
