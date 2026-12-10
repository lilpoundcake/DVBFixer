# Distal VAL/THR repair from qualified heavy-atom parents

Repeat the exact 55 sites in the [raw-deposition study](public-grid-ref2015.md)
without selecting sites by their scores. These are repeat measurements, not
55 new sites. Keep the 37-site expansion and 18 older sites distinguishable.

1. Prepare once per deposition, before masking. Remove H/D from the benchmark
   copy (150 H in 1FNA); leave observed heavy atom lines, waters and identifiers
   intact. Omit SEQRES from the shared coordinate input to prevent generation
   of unobserved residues, and omit its derived MASTER record. Keep the raw
   input separately. This does not test retention of measured H.
2. Use the chemical backend on the intact heavy model to complete unrelated
   background atoms: 1FNA lacked nine sidechain atoms, 1ROP seven. Supply
   the missing terminal OXT on 1RIS and 1ROP. Reuse only these additions;
   preserve every deposited heavy atom record. A trial using legacy to build
   the missing background failed the unmasked 1FNA chirality control; retained
   in `tmp/prepared-grid-01`. A subsequent parent-control run exposed
   SEQRES-driven extra residues in legacy (`tmp/prepared-grid-02`); neither
   run contributes numbers here.
3. Qualify each complete parent with both public `prepare` backends and
   independent OpenMM system construction. Require unchanged heavy-atom
   inventory. All eight final parents gave matching particle counts across
   backends. Delete exactly two deposited tips per mask. Check byte identity
   against the original tip records and require that only the target residue
   is incomplete, and only at those two atom names.
4. Run all four arms on the same hashed input. Compare final published PDB,
   independent system readback, local geometry, exact `.dat` ownership and
   held-out pose separately. The research ranking changes no public default.

Retained final run: `tmp/prepared-grid-03`. Replay in the same environment
as the raw study using `python -m scripts.probe_prepared_branch_grid
tmp/public-grid-ref2015-01 NEW_DIRECTORY`. The earlier directory supplies
only the frozen panel definition and checkout launcher; all parents and
masked runs are rebuilt. See [paired results](prepared-branch-grid.csv).

All four arms published and rebuilt systems on 55/55; all preserved observed
heavy coordinates and restored exactly the two target heavy atoms with exact
`.dat` inventory (hydrogen additions included). Final local geometry passed
49/55 current, 55/55 fixed-CB axis, 53/55 ref2015 route, and 12/55 legacy.
On the 37 expansion sites the corresponding counts were 31, 37, 35, and 5.
On the 31 mutual current/axis expansion passes, median exact-name tip RMSD
fell from 2.430 to 0.219 Å. Legacy won all five mutual legacy/axis expansion
passes (medians 0.198 vs 0.525 Å); it won 10/12 including replay. Geometry
and pose accuracy are distinct endpoints; these are single runs per arm.

## Fixed-CB integration and numerical endpoint correction

The opt-in chemical backend now evaluates its three-position grid for exactly
the missing VAL CG1/CG2 or THR OG1/CG2 pair with observed CB. Removing CB
from the torsion roots does not remove its observation or move it. At 1ROP
THR A7, RDKit's −120° transform changed the axis endpoint by 1.11e−16 Å,
causing the exact-observation test to discard the entire candidate. Restore
that endpoint's exact bits for bounded floating-point roundoff only; reject
larger displacement and continue to check all other observations. All three
attempts now survive at A7. The published pose error drops from 2.530 to
0.220 Å versus legacy's 0.198 Å. No Rosetta score is used.

`scripts/probe_fixed_cb_followup.py` enrolls the first two unused eligible
sites per residue type per qualified parent. This supplied 24 new sites in
seven of the same structures, not independent depositions. The initial axis
run preceded the endpoint correction. The final uninstrumented `prepare`
rerun used identical hashed masks for all 79 sites and was compared with the
retained old, axis, and legacy runs. New results:

| 24 follow-up masks | Previous chemical | Final chemical | Legacy/PDBFixer |
|---|---:|---:|---:|
| Output, exact heavy inventory/fixed coordinates, exact `.dat`, system | 24 | 24 | 24 |
| Also passes local geometry | 21 | 23 | 2 |

On 20 mutually passing old/final sites, median exact-name RMSD fell from
1.239 to 0.143 Å (ten improvements, ten ties). On the two mutually passing
legacy/final sites, medians were 0.278/0.101 Å. The 55-site replay gave
49/54/12 local passes (previous/final/legacy); legacy still wins ten of
twelve mutual passes. Relative to the pre-correction fixed-CB pilot, four
published heavy poses improved across 79 masks and 75 tied. The final strict
local audit flags short donor-H···OG1 contacts on 1IGD THR6 (1.698 Å; same
heavy pose as the pilot) and 1FNA THR39 (1.754 Å; heavy RMSD 2.393→0.139 Å).
Keep both findings; heavy-pose accuracy and final hydrogen geometry differ.
See [paired measurements](fixed-cb-followup.csv),
`tmp/fixed-cb-followup-01/` and `tmp/fixed-cb-release-check-01/`.

### Audit of the 11 locally passing errors above 1 Å

[Per-site results](fixed-cb-tail-audit.csv). Rerunning the current heavy grid
and logging candidates before scoring the hidden atoms showed nine selection
errors (an admitted candidate below 1 Å), one coverage limit (1IGD THR16;
the chosen 1.222 Å candidate was the best), and one pre-grid baseline refusal
(1KTE VAL5; joint-template fallback). Symmetry correction alone did not
bring any of the three VAL errors below 1 Å. On 2RN2 VAL54 the best admitted
pose was 0.147 Å vs 2.438 Å selected and 0.352 Å for legacy; its squared
overlap score exceeded the selected score by only 0.01076 Å².

Private tie-breaker experiment: `python -m scripts.probe_branch_anchor_vote NEW_DIR`.
Ten separate PDBs supplied 273 complete VAL/THR examples. Each contributed
at most one nearest same-residue donor per query. Rank closeness by squared
wrapped phi/psi differences (scale 30°) and N–CA–CB/C–CA–CB angle differences
(scale 2°). Among seven nearest donor structures, require five agreeing
chi1 wells and a candidate within 0.10 Å² of the current squared-overlap
score. No change to grid, coordinates or validators. Freeze the four transfer
parents (1CSP, 2CI2, 1UBI, 1CRN) and criteria before evaluating the outputs;
all passed parent preflight. Use the first four eligible internal sites per
type where available. These depositions are new to this fixed-CB comparison,
not necessarily to earlier project research.

On the 79 replay masks this fixed A54, but changed 1ACF THR17 from 0.525 to
2.648 Å and 1IGD VAL47 from 0.076 to 2.455 Å. Errors above 1 Å rose from
11 to 12. On 27 transfer masks the rule switched no choices; current/vote
each had three errors above 1 Å. Current/vote/legacy each published, preserved
the exact heavy input and additions, had exact `.dat` ownership, and built
27/27 systems. Local passes were 27/26/5. The extra local finding on 1UBI
THR9 appeared despite identical heavy pose. Legacy was closer on all five
mutual passes. **Do not adopt the vote or tune its thresholds on this panel.**
See [paired results](fixed-cb-anchor-vote.csv); full runs, registered sources
and pre-truth decisions: `tmp/branch-anchor-vote-01/`, `tmp/fixed-cb-tail-audit-01/`.
