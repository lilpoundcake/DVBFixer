# Eight retrospective aromatic inputs: metadata review

All eight available cells passed the [frozen input protocol](chemical-reconstruction-aromatic-placement-inputs-v1.md)
(`4495b5e`). Each has its original whole-sidechain mask, one fully generated
aromatic block, a nondegenerate fixed CA/N/C frame, and the complete admitted
fixed context. Exact identities include model, chain, residue number, insertion
code, occurrence and altloc. The original 1CRN TRP slot is absent.

| Target | Ring + flexible atoms | Fixed atoms | Eligible separation pairs | Residuals / hard rows | Tree-eligible / all intrinsic labels |
|---|---|---:|---:|---:|---:|
| 1TIM A/PHE6 | 6 + CB | 3733 | 26133 | 26164 / 26189 | 2/2 |
| 1TIM A/TYR47 | 6 + CB, OH | 3732 | 29862 | 29897 / 29932 | 2/2 |
| 1TIM A/TRP12 | 9 + CB | 3730 | 37315 | 37361 / 37379 | 2/6 |
| 1CRN A/PHE13 | 6 + CB | 320 | 2242 | 2273 / 2298 | 2/2 |
| 1CRN A/TYR29 | 6 + CB, OH | 319 | 2558 | 2593 / 2628 | 2/2 |
| 2CI2 I/PHE69 | 6 + CB | 578 | 4048 | 4079 / 4104 | 2/2 |
| 2CI2 I/TYR61 | 6 + CB, OH | 577 | 4622 | 4657 / 4692 | 2/2 |
| 2CI2 I/TRP24 | 9 + CB | 575 | 5765 | 5811 / 5829 | 2/6 |

PHE/TYR ring atoms are CG, CD1, CD2, CE1, CE2, CZ. TRP ring atoms are CG,
CD1, CD2, NE1, CE2, CE3, CZ2, CZ3, CH2; they belong to **one** fused block.
The source views carry respectively 11/13/5, 12/15/6 and 15/20/8
bond/angle/declared-constraint rows for PHE/TYR/TRP. These include real
stereo-frame, distance and planarity constraints absent from the synthetic
placement controls. The largest vector is below the 65,536-scalar cap without
cropping. Unassessed context components (493/45/128 for 1TIM/1CRN/2CI2)
remain in the views; retained coordinates do not imply chemical assessment.

On readback, known observations exactly matched masked PDB records, generated
identities were disjoint from observations, and no ideal/held-out positions
were present in the exported scalar/graph payload. The review did not use
previous predictions or reference scores. All eight source admissions and FT1
plans were decoded and audited. The per-cell admission files carry the full
identity-indexed metric, constraint, observation, link and pair inventories.
Local root: `tmp/chemical-reconstruction-cycle-solver-v1/aromatic-placement-inputs-01`;
manifest SHA-256 `a9edfb209574ddcaf943bebf2047f6400fd545499940f24cf988509845094ce1`.

**Ready as inputs: 8/8. Ready to run the chemical comparison: 0/8.** No
source-specific intrinsic bodies were constructed or accepted. The FT1 unit
runner accepts synthetic authority only; the placement prototype has one
synthetic linker, hard-coded metrics and no chemical global-L audit. The
next implementation must bind source-derived intrinsic bodies and implement
all flexible atoms, constraints, full-context acceptance and source transport
before the separately authorized comparison. Label availability is not a
forecast of geometry success. No optimizer, native scoring or PDB output here.
