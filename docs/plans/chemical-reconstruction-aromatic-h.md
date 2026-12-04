# Rounded aromatic heavy pose → complete selected-residue H

Private end-to-end control. First use all nine original (not locally refined)
primaries in `physical-primary-05`, manifest
`1075e7479e71b89a8e2f5516a36c8936c51116cc8663f35ba7defa944e19ff16`.
Rebind source, selection, raw and rounded heavy audits and coordinate transport.
Only rounded generated coordinates may condition complete H. Preserve original
observation/connection records and outer generated ownership; use the existing
declared H compiler, conditional CIP and exhaustive staged pair audit without
changing limits. One H attempt, no fallback on failure.

If any site passes end to end, test a separate panel: second interior occurrence
of each PHE/TYR/TRP in chain A of the tracked 1FR2 and 1UBQ fixtures. For each
slot compare whole sidechain and CB-retained masks, with no substitutes.
Freeze exact sites before construction. Use geometric heavy starts and the
original overlap+χ winner, six ring angles (0,+30,−30,+60,−60,+90) for TRP,
zero for phenyl rings. Lock decisions before held-out heavy RMSD; no native
H accuracy inference. Report exclusions and failures at their actual stage.

## Results

The nine frozen full-sidechain primaries passed the heavy-to-H handoff:
three PHE, three TYR and three TRP. Each PHE/TYR produced nine H; each
TRP produced ten. Both H envelopes used exactly the same rounded heavy
checkpoint, with the original observations retained separately. The
constructor-free verifier re-read the heavy sources, parent selection,
intrinsic branches and geometry; it recompiled H plans, decoded the saved
proposals, and recomputed raw/rounded geometry, conditional CIP, pair
coverage and role-separated envelopes. All nine passed. The heavy pose
itself can still be inaccurate: 1TRI TRP90 passed with 4.311 Å exact-name
heavy RMSD. Geometry acceptance is not native pose recovery.

In the transfer panel, three of six residue slots contained the designated
second occurrence. Both mask arms passed at every such site:

| Site | Whole: added heavy / H | Whole heavy RMSD (Å) | CB retained: added heavy / H | CB-retained heavy RMSD (Å) |
|---|---:|---:|---:|---:|
| 1FR2 A/PHE40 | 7 / 9 | 1.847 | 6 / 9 | 2.003 |
| 1FR2 A/TYR54 | 8 / 9 | 1.702 | 7 / 9 | 1.818 |
| 1UBQ A/PHE45 | 7 / 9 | 0.296 | 6 / 9 | 0.407 |

RMSD is exact deposited name, fixed frame, over the missing heavy atoms
in that arm; the two columns use different atom sets. 1FR2/TRP and
1UBQ/TYR,TRP had no second interior occurrence (six absent mask slots).
No geometry refusals among the six scored transfer arms, no partial-TRP
transfer evidence, no H-native reference score. This is bounded
selected-residue completion, not whole-complex protonation or MD readiness.

Run manifests under `tmp/chemical-reconstruction-cycle-solver-v1/`:

- `aromatic-H-01/complete.json`: `e6fe605c18bddf4f15d13386daf38f7360c43d2c3b8f615c3776cf3ade0b2e04`
- `aromatic-H-02/complete.json`: `1d375e23297be5ca13ba1519401f798716aadd2a405e028447ac2929ed15a724`

`scripts/chemical_reconstruction_aromatic_h_verify.py OUTPUT PIN` rechecks
each manifest without invoking either coordinate constructor.

## Final bounded coverage check: TRP with retained CB

Before dispatch: use **both** admitted sites from the sealed third-occurrence
TRP panel (`indole-bend-transfer-03`, pin
`6c99725758f36477d06b7be022456c44f3d77f70975244ba8c43b7b7058191b1`):
1LZ1 A/TRP64 and 2LZM A/TRP158. This is a new fixed-CB/H task on previously
examined structures/sites. Retain the former five-slot screening record; no
new claim for 1IGD, 1SHG or 1LZA. Fix all observations including CB, withhold
only the nine indole atoms. Use the same six-angle geometric ranking, one
complete-H attempt on the rounded primary, and the same audits and held-out
score. Do not select or substitute a different heavy pose after H placement.
Report both outcomes including refusals. Close this check regardless of outcome.

Both sites passed, including raw/rounded geometry, conditional CIP and
pair accounting. At each site CB remained a source observation, all nine
indole atoms remained generated heavy atoms, and the complete selected TRP
hydrogen mask contained ten atoms. Exact-name fixed-frame RMSD on the nine
withheld heavy atoms was **0.340 Å** (1LZ1 TRP64) and **0.749 Å** (2LZM
TRP158). Neither value is an H RMSD. The verifier reproduced both results
from the saved parents and H proposals without constructing coordinates,
and still reproduced the nine historical and six paired-transfer results.
`aromatic-H-03/complete.json` SHA-256:
`4f2209bb0f53c6a98827da8652800c8250abced2fc415c17395d1c74ab25ce37`.

**Final bounded result:** 17 executed arms at 14 distinct sites; six absent
mask slots in the second panel remain absent. PHE, TYR and TRP each have at
least one passing whole-sidechain and one passing measured-CB example of the
heavy→H handoff. This establishes that this private path can carry those
two mask types through reconstruction and audit. It does not characterize
arbitrary missing subsets, establish native H positions, or qualify a public
preparation backend.

## Partial observed ring → complete H: protocol before enrollment

Use the 12 original packing sites, taking the frozen winner from each of
`aromatic-fixed-cg-01` and `aromatic-fixed-edge-01` (CG/CD1 least-squares
arm). CB remains observed in both. Keep all observed ring atoms outside the
generated-heavy mask. Recheck actual request, ranked label, fixed and added
identities, raw/rounded geometry and parent evidence before passing the
rounded additions to the same complete-H compiler and combined audit.
If both patterns return a passing handoff, screen the **fourth** interior
occurrence of each PHE/TYR/TRP in the original first chain of the pinned
1B0O, 1PYP and 1TRI sources from `physical-primary-05`. Freeze literal
identities before generation. No replacement if absent/incompatible. Use
the same CG and CG/CD1 constructors and frozen selection as the historical
runs. No repeated H proposals, altered angle, observed-atom relabeling or
refitting to the held-out coordinates. Score rounded missing-heavy atoms
only after all H decisions, separately by arm; report each failure stage.

All 24 historical arms (12 sites × two masks) passed end to end. The
fourth-occurrence ledger was frozen as
`3d12b2fe7b6b00a4c36b7721f6e9dea87839ca348c7ff23bba39ffbdab7b44d4`.
Eight of nine slots were present; 1B0O had no fourth interior TRP. Both
heavy masks passed on all eight. Results below are rounded exact-name
RMSDs in Å over only the atoms missing in that column:

| Site | CG fixed | CG and CD1 fixed | Complete-H result (both arms) |
|---|---:|---:|---|
| 1B0O PHE151 | 2.140 | 0.015 | pass |
| 1B0O TYR102 | 1.944 | 0.050 | pass |
| 1PYP PHE83 | 1.417 | 0.119 | pass |
| 1PYP TYR35 | 0.587 | 0.106 | pass |
| 1PYP TRP187 | 0.960 | 0.186 | pass |
| 1TRI PHE86 | 0.350 | 0.159 | pass |
| 1TRI TYR210 | 1.930 | 0.204 | pass |
| 1TRI TRP170 | 0.096 | 0.113 | reject: C–CA–HA angle |

For comparison on identical atoms, omit CD1 from CG-only scoring as well.
The transfer median then changes from 1.186 to 0.116 Å, with seven of eight
improved. Historical matched medians were 0.373/0.137 Å (ten of twelve
improved). These are heavy-only scores; both heavy scores at TRP170 are
retained even though the combined result failed. On both masks its sole
failing authority angle was C–CA–HA: raw 103.764°, rounded 103.779°,
target 109.440° ± 5°. CA remained conditionally S. No coordinates were
moved or reselected to pass. Fourteen of sixteen executed transfer arms
passed the combined audit. No observed CG/CD1 entered generated ownership.

Constructor-free readback: `scripts/chemical_reconstruction_observed_ring_h_verify.py OUTPUT PIN`.
Run manifests under `tmp/chemical-reconstruction-cycle-solver-v1/`:
`observed-ring-H-01` `5e138cc8e8a9b8cde5ad69db39a41ca2b4987033bbc941638e537da7527378ab`;
`observed-ring-H-02` `81e6ca7276db3988620272d4c093d2ff5195400c0bdee172a27eecc11f301dd3`.

**Separate single-H direction experiment.** Keep both original panels sealed.
Only for a rejected complete proposal with exclusively authority-angle findings,
inspect generated single H on a declared three-heavy sp3 group. If the three
H angles pass in raw and rounded geometry, leave the group alone. Otherwise
try one direction with equal signed deviation from its three authority angles:
solve the three fixed-direction dot products and seek unit length within the
unchanged angular tolerance. Retain the authority bond length. No root means
no such proposal; no wider tolerance, heavy motion, reference fitting or
stereo reflection. Re-audit raw and rounded complete envelopes, including CIP
and clashes. Accepted original proposals must remain coordinate-identical.
These are retrospective controls, not a production launch criterion.

On the two sealed panels, the 38 accepted proposals were unchanged. The two
previously rejected TRP170 proposals passed after changing HA only (one site,
two ring masks). `single-H-direction-01/complete.json`:
`72ecd852ece9411eedd5c55bcbb1a0f76dec2b522716099cde8abfe84f9d52eb`.
