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
