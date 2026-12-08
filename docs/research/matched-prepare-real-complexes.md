# Matched `prepare` runs on deposited protein structures and complexes

Tested commit: `7c1b059`, native macOS. One public CLI run per backend per
input, pH 7, `--keep-water --atom-naming standard`. The input digest is the
same across each pair. The reconstruction backend received its applicable
named CCD dictionaries and parameterization inputs; `legacy` used its
automatic ligand route. No external XML was supplied during readback except
parameters actually emitted with that result.

The denominators are **input cases**, not independent draws from the PDB.
Report CLI output, target recovery, local geometry, and direct system
creation separately. A direct build means OpenMM `ForceField.createSystem`
from the saved PDB with ff19SB/TIP3P and any emitted XML. This is a test of
the delivered artifacts, not of what could be achieved by parametrizing the
system afterwards. An input refusal does not establish that the masked site
itself was irreparable. Runs on native files test retention, not repair.
Identity readback compares chain, residue number, insertion code and atom
name; nonwater heterogen retention additionally requires the same residue
name. This test is intentionally sensitive to renaming and does not qualify
alternate-conformer preservation or metal coordination chemistry. One CLI
invocation per cell does not estimate repeatability.

## Protein targets and mixed controls

| Masked inputs | Backend | Output pairs | Named targets + local geometry | Direct systems |
|---|---|---:|---:|---:|
| 20 residue types, 17 sites on 1UBQ and 3 on 1FR2 | legacy | 19/20 | 5/20 | 19/20 |
| Same | chemical-reconstruction | 16/20 | 15/20 | 16/20 |
| 9 additional PDBs, backbone O and distal sidechain atom | legacy | 9/9 | 2/9 | 7/9 |
| Same | chemical-reconstruction | 6/9 | 3/9 | 6/9 |
| 1TIM GLN53 C/O | legacy | 1/1 | 0/1 | 1/1 |
| Same | chemical-reconstruction | 1/1 | 1/1 | 1/1 |

The local audit uses the common heavy-atom graph/geometry and contact checks
on the *hydrogenated, serialized file*. Four published reconstruction outputs
failed this additional contact check (ASP, 2CI2, 1CSP, 1PGB): all four are
O···H contacts, 1.581–1.764 Å against a 1.820 Å cutoff. The screen does not
classify hydrogen-bond directionality, so a flag is not an adjudicated
physical clash. Across 29 legacy protein-target outputs, 18 had angle
findings, 7 had bond-length findings, and 22 had H postflight findings;
these sets overlap. Across the first panel of 35 inputs, 180 of 182 legacy
H findings were sibling H in retained waters (one additional water bond
length and one nonwater coincidence). Do not attribute these water findings
to the repaired protein sites. There were no D-Cα findings in either arm. Do not equate
backend acceptance with independent validation. On the constructed mixed
acetate + two LYS control, reconstruction recovered both protein sites and
the acetate methyl C, and emitted a buildable system; legacy wrote a pair
without the missing ligand C or an ACT template.

In four separate oxygen deletions on the same deposited 1CTF sulfate,
reconstruction restored 3/4 with CCD-consistent local geometry and a buildable
system; O3 was refused for a contact. Legacy wrote 4/4 pairs, restored 0/4
missing sulfate O atoms, and yielded 0/4 direct systems. For the three
restorations the largest angle differences from the *deposited* sulfate per
case were 13.8–15.9° (held-out O displacement 0.36–0.42 Å); passing an ideal
geometry check is distinct from reproducing the exact deposited geometry.

Local run artifacts, CLI commands, frozen inputs and checksums, and readback
are under `tmp/chemical-reconstruction-cycle-solver-v1/` in
`matched-prepare-expanded-01/` and `real-complex-prepare-01/`.

## Real complexes: 13 sources, 25 distinct nonwater component names

| Input | Backend | Successful output pairs | Removed atom recovered in published file | Direct systems | Passed all file checks |
|---|---|---:|---:|---:|---:|
| 13 native inputs | legacy | 11 | — | 1 | 0 |
| Same | chemical-reconstruction | 2 | — | 2 | 2 |
| 13 single HETATM deletions | legacy | 12 | 0 | 0 | 0 |
| Same | chemical-reconstruction | 0 | 0 | 0 | 0 |
| 1STP O3 deletion with declared A:133 free C-end | legacy | 1 | 0 | 0 | 0 |
| Same | chemical-reconstruction | 1 | 1 | 1 | 1 |

These are 54 CLI calls; no timeouts. The secondary 1STP case reuses the
same damaged bytes. The zinc-only 1CA2 case has no deletion; 1JST has two
separate cases (ATP and TPO). The native 7X35 and 3RY6 cases use repository
structure files, not a claim that those files are untouched archive entries.
See the [per-run CSV](matched-prepare-real-complexes.csv) for both panels.
`checked_file` requires target completion/geometry when applicable, H
postflight, chirality, direct build, observed heavy identities and coordinates,
and exact added-atom keys. `local_issues` reports deposited-reference deviations
separately from `ccd_issues`; ideal ligand geometry is used for `target_geometry`.

- Complete 7X35 palmitate and 1CTF sulfate passed reconstruction readback,
  including all explicit input edges. Removing PLM CG failed anchor RMSD;
  removing sulfate O3 failed the contact check. The four-mask sulfate panel
  above must not be added as four independent structures.
- On 1STP, the private heavy checkpoint already contained the restored biotin
  oxygen, but the unqualified protein terminus prevented complete publication.
  Declaring A:133 as free yielded a checked 2,028-particle system.
- On 181L/182L (BNZ/BZF and HED) chloride blocked admission. On 2GBP/3PTB
  (glucose/benzamidine), calcium blocked it; 1CA2 zinc also refused. Legacy's
  one native direct system, 1CA2, had 32 H findings and none of the four
  deposited LINK edges in the read-back OpenMM topology.
- 1A3N (heme), 1ABE (arabinose) and 1AKE (AP5) required explicit altloc
  selection. 3RY6 failed on linked glycan NDG; 1JST on TPO in the ATP/Mn
  complex. These are first blockers of real inputs, not isolated component
  performance estimates. No partners were stripped to obtain a pass.

## Error triage and repair queue

Follow-up replays in `error-triage-qe1gufoj/` retain the original masks.
With a separate `altlocs --policy occupancy` projection and selection JSON,
1A3N reached the unsupported heme chemistry, 1ABE reached a terminal
A/LYS306 C–O of 1.416 Å, and 1AKE reached A/AP5215/O1G occupancy 0.50.
The damaged AP5 is on chain B; chain A is retained context. None of these
three projections published a complete result. They do not replace the
original refusals. The CLI now preserves the underlying CCD failure text
(including measured and allowed anchor RMSD), separates ligand occupancy,
explicit H and identity errors, and identifies the colliding sulfate partner.

| Priority / failure | Proposed change | Acceptance check |
|---|---|---|
| 1. Successful legacy exit with missing ligand heavy atoms | When component authority is available, compare input and output inventories to it. Report missing atoms, graph completeness and parameter readiness separately. Preserve the existing automatic no-dictionary route; mark completeness unknown where it cannot be established. | Replay the 12 published damaged legacy outputs; none may be described as fully restored. Keep complete mapped acetate as a positive control. |
| 2. Context versus repair target | Add a preflight per component with target/retained role, blocker, and required template. First implement exact preservation and parameterization of **isolated** monatomic ions such as chloride; snapshot charge, identity and coordinates, verify no coordination edges. | 181L/182L get past chloride with no stripped partners. Qualify BNZ/BZF/HED separately before claiming end-to-end success. |
| 3. Alternative states and termini | Reuse the SHA-bound altloc selection report; expose unresolved partial occupancy and both source and selected identities. Inspect TER/SEQRES and terminal template bonds before H placement. Offer `--free-c-end` only for an explicitly intended fragment. | Replay 1A3N, 1ABE, 1AKE, 1BPI, 1R69, 1FR2 and the paired 1STP control. Preserve occupancies; do not treat 1ABE's long observed bond as evidence of a free fragment. |
| 4. Flexible isolated ligands | Replace whole-component rigid fitting for eligible single-atom deletions with local bonded-anchor fitting plus bounded torsion candidates. Use the named CCD graph, retain every observed coordinate, reject underdetermined placements and test stereochemistry, clashes and direct system creation. | 7X35 PLM CG: current rigid RMSD **0.831 Å** versus **0.350 Å** maximum. Blind-mask additional lipid atoms and other conformers; preserve complete PLM. Do not relax the rigid tolerance globally. |
| 5. Contacts with fixed solvent | Report the blocker. For 1CTF O3 the generated O···water O is **1.863 Å** versus **2.140 Å** minimum. Even the deposited O3 is only **1.944 Å** from HOH131/O. A bounded sampled tilt (1–12°, 10° azimuth grid) did not pass; this is not an impossibility proof. | Keep O1/O2/O4 passing and this input explicitly refused unless an independently validated candidate clears the same checks. Water removal/repositioning would be a different protocol. |
| 6. Metal and covalent chemistry | Separate nonbonded ion retention, metal coordination, and covalently linked component repair. Resolve and verify named LINK/CONECT endpoints on readback. For heme require explicit chemical state and a compatible parameter model; for TPO/glycans require linked templates, including leaving atoms and external bonds. | 1CA2: compare all four Zn edges, not just `createSystem`. Test 3PTB/2GBP Ca, 1A3N heme, 3RY6 N-glycan, and 1JST TPO/Mn/ATP independently; unknown coordination models remain unsupported. |
| 7. Protein naming, protonation and H | Diff exact identities before/after OpenMM parsing (1BTA) and before naming conversion (legacy AP5); resolve only bijective aliases. Report required vs predicted HIS states and precedence rather than overruling a locked state. In legacy use rigid-water geometry for generated water H and rerun rounded H checks. Classify directional O···H contacts separately from heavy clashes. | 1BTA preserves observations; 1AKE has no duplicate ligand-H names; all20-HIS has consistent state or explicit refusal; legacy water controls include all20-LYS and 2GBP. Repeat the 30 protein masks with site and whole-file findings counted separately. |

Use the frozen inputs for paired before/after results; audit restoration,
local geometry, explicit links, observed coordinates, `.dat` ownership,
H geometry and direct system creation independently. Do not count progress
past one blocker as a successful complex.

### First implementation: inventory and isolated chloride

The legacy CLI accepts the pinned `--ccd` as a readback diagnostic. In the
12 archived successful deletion cases, the target-specific check identified
the missing atom directly in seven cases (BNZ, BZF, SO4, ATP, BTN, BEN,
PLM); two had ambiguous inventories (HEM, ARA) and three lacked an exactly
matching output residue (TPO, BGC, NAG). None of the twelve target sites
was reported complete. Twelve fresh public legacy runs on the same damaged
inputs with the target CCD reproduced those classifications (all exited 0).
With and without acetate CH3, two real CLI controls
reported four heavy atoms present and missing CH3 respectively. This is a
diagnostic, not repair, graph validation or strict failure on mismatch.

On the reconstruction route, an isolated chloride requires its pinned
monatomic anion CCD, exact site/element identity, full occupancy, no explicit
links and no suspect close heavy-atom contact. The standard water/ion XML
supplies the parameters. A 1PGB-derived control with one distant observed
Cl- passed serialized readback: 856 particles, charge −1, no external bonds,
original chloride record unchanged, no chloride in added-atom ownership.
Both original 181L/182L damaged inputs still refused: the first CL (A173)
passed this stage, but the second (A178) has occupancy 0.50. It was neither
removed nor silently turned into a full site. Evidence, including the first
malformed synthetic control with misplaced MASTER, is in
`inventory-chloride-g9z8_cyp/`. No real-complex completion is claimed here.

### Terminal PLM carbon and legacy water (2026-12-08)

The original 7X35 CG-deletion input now passes public `prepare` with its
unchanged pinned PLM CCD. After whole-component rigid fit refuses, a local
proposal is available for a single saturated neutral CH3–CH2–CH2–C tip.
It preserves the CCD terminal bond length, angle and near-trans torsion in
the observed three-carbon frame. It accepts that proposal only when its
rounded clearance from the environment passes the contact limit and is
better than both ±120° staggered alternatives. This models a plausible
pose; three anchors do not determine the terminal torsion by themselves.
The existing geometry, chirality, whole-H and parameter verification still
apply. Internal chain deletions are not covered by this fallback.

Independent readback (`local-plm-9cmwa1mx/readback.json`): CF–CG 1.529 Å,
CE–CF–CG 109.57°, held-out displacement 0.251 Å; all 5,928 observed atom
records unchanged and exact `.dat` ownership of 5,781 additions. The saved
PDB plus the emitted GAFF2/RESP XML rebuilt a 11,709-particle system. PLM
has the **neutral acid** state specified by this CCD (net charge zero).
This changes one specific formerly refused case; the other 12 damaged
complexes were not rerun as an updated cohort.

As a separate local transfer check, on downloaded RCSB 1E7H four of seven
PLM instances already lacked heavy atoms and were excluded. All three
initially complete PLMs were tested with independent single CG and CF masks,
retaining the surrounding complex. CG at A1002/A1004 passed local heavy
repair (0.245/0.595 Å from held-out coordinates); A1006 refused conflicting
rotamer/contact evidence. All three internal CF deletions refused. These
are local readbacks, not six full `prepare` runs (`transfer.json`).

Legacy now fits newly added H1/H2 of three-site HOH to the selected stock
force field's rigid-water constraints, before the existing general H repair.
The fit does not change O or refit sites with an existing water H. It does
not infer rigid geometry for arbitrary custom XML. On the frozen 30 protein
cases plus native 2GBP, 31/31 runs wrote output; independent rounded
readback found zero water-H findings. Across 1,669 waters the largest error
over both O–H distances and H–H separation was 0.00128 Å. Two nonwater H
findings remained in each of all20-TRP and 2GBP. Of the 30 protein cases,
6 passed local heavy geometry and 28 built direct systems; 2GBP still lacked
a complete terminal template. Water fitting is not a heavy-atom or
whole-complex fix. Logs and separate local, system and water checks:
`water-projection-39pns_r5/`.

### Input names and fragment termini (2026-12-08)

In the frozen 1BTA transfer case, the only missing input name after OpenMM
readback was A:1 H1; the only new name was H on that same residue. The
working topology may now use this alias only for a canonical first residue
with matching site, residue name, atom serial, hydrogen element, N bond and
PDB-precision coordinates and an otherwise bijective atom inventory. The
deposited H1 record stays in the output and is not owned as a new H. The
default run now passes: 1,432 original atom records, two heavy additions,
clean local audit and a direct 1,434-particle system.

A fresh public replay of the same 30 protein masks with their original flags
published 24/30; 21/30 passed the unchanged local target audit. All 24 pairs
rebuilt a system with their emitted parameters, preserved the input atom
records, matched `.dat` ownership, and passed global L and H checks. Previous
counts were 23/30 published and 19/30 locally clean; do not attribute both
extra local passes to the alias fix (H placements vary across runs).
The three contact flags were ASP OD1···H, 2CI2 O···H and 1CSP O···water H:
1.582/1.764/1.735 Å, with donor–H–acceptor angles 144/170/158°. The screen
is unchanged; these measurements alone do not classify a physical clash.

Four default refusals are truncated C-ends: 1R69 A:63 lacks six residues,
and the three 1FR2 masks (CYS, MET, TRP) each lack one after A:85 and two
after B:132. Read-only inspection and whole-file preparation report these
sites. Heavy repair can complete independently; whole-system preparation
refuses before protonation unless the fragment chemistry is declared.
Four separate controls with those free ends explicitly declared passed
local audits, direct builds, H/L geometry and identity/ownership readbacks
(1,099 particles for 1R69, 3,342 for each 1FR2 mask). Do not count these
as four new default successes. Biotin 1STP likewise reports a 26-residue
suffix after A:133 and builds a 2,028-particle system with the declaration.

The remaining two protein default refusals are 1UBQ A:68 (declared HIP vs
whole-H HIE) and 1BPI alternate conformers. After a separate `altlocs
--policy occupancy` projection of 1BPI and adding the pinned PO4 dictionary,
the next refusal is A:59 phosphate P at occupancy 0.50. No occupancy was
rewritten. Logs, selection report, controls, atom and system readbacks:
`identity-termini-jmpo_lv1/`.
