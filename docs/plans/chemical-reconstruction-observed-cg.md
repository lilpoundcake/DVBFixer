# One observed ring atom: CG anchored aromatic placement

Freeze all twelve sites of the [fixed-CB study](chemical-reconstruction-observed-cb.md).
Hold CB and CG fixed. Reuse its authenticated intrinsic ring bodies, never
its selected poses as starts. Put the named body CG on observed CG and use
the observed CB–CG axis and CA–CB direction to orient it. The measured axis
removes the need for four χ1 guesses. Keep the two original face orientations
and previous χ2 offsets; carry the TYR hydroxyl with the body. No optimization.

The private adapter uses a complete intrinsic body, checks coincidence with
the deposited CG within 1e-10 Å, then independently audits the assembled body
with the exact observed CG and the true generated-only return on its own
masked request. Retain the strict previous placement audit as an additional
gate. Preserve the existing generic partial-ring refusal; no other observed
ring pattern is admitted by this experiment. Keep failed sites in the twelve.
Lock the frozen overlap+χ winner before scoring. Compare rounded exact-name
RMSD to the previous fixed-CB winner on the same distal atoms (5/6/8 for
PHE/TYR/TRP). No replacement sites, retuning or implicit movement of CG.

## Frozen results (`295ae8a`)

All 12 sites produced a selection passing raw and rounded geometry, global L
and named-body transport. Separate readback reproduced pool choices, checked
exact masked observation binding and disjoint generated-only outputs, and
remeasured both returns on identical distal atom identities.

| Structure | PHE fixed CB → fixed CG | TYR fixed CB → fixed CG | TRP fixed CB → fixed CG |
|---|---:|---:|---:|
| 1GCS | 0.243 → 0.188 | 1.998 → 1.947 | 0.763 → 0.622 |
| 1HNG | 1.075 → 0.423 | 2.338 → 1.945 | 4.044 → 0.122 |
| 1REI | 0.746 → 0.189 | 0.573 → 1.911 | 1.114 → 0.325 |
| 2CPL | 0.780 → 0.161 | 0.914 → 1.814 | 0.321 → 0.181 |

Rounded fixed-frame exact-name RMSD in Å. Ten sites improved, two TYRs
worsened. Cohort medians: 0.847 → 0.374 Å; median paired change −0.267 Å.
Coverage and accuracy apply to new masks on four previously scored structures.
`aromatic-fixed-cg-01/complete.json` SHA-256:
`85cce45b8b204bbd56d277cc9b1c48d150554bf976caa786ee9144d137cc936a`.

**Separate two-anchor feasibility check.** With both CG and CD1 treated as
observations, their measured separation differs from that of every retained
qualified raw body on every site. Per-site minimum absolute length mismatch
ranges from 0.00216 to 0.03857 Å. Rigid transforms preserve distance, so
none can satisfy both exact anchors simultaneously. No two-anchor poses were
constructed or scored. The per-site measurements are in
`aromatic-cg-cd1-edge-preflight-01.json` beside the run.
