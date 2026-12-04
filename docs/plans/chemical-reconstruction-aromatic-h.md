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
