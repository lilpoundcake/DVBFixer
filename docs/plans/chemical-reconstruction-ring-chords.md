# Two nonbonded ring anchors

Freeze two new mask series on all nine sites in the [edge transfer
ledger](chemical-reconstruction-edge-transfer.md). Both retain CB and CG:
chord retains CE2; distal retains CZ for PHE/TYR or CH2 for TRP. No other
ring observations. Nine previously evaluated sites, 18 new masks, three
missing interior target types in the original twelve-entry screening ledger.
Run both masks regardless of the first outcome. Use the same planar frame
from CB and the two ring anchors, both face orientations, intrinsic branch
policy, axial scaling, least squares, audits and selector. Preserve refusals,
including degenerate or unstable frames; no alternate normal or retries.
Within each series lock decisions before scoring and compare rounded RMSD
only on identical generated atoms. Distinct masks have different atom sets;
do not interpret raw cross-series RMSD differences as paired method effects.
After selection, examine the perpendicular distance of CB from the anchor
line to diagnose frame sensitivity, particularly for para-substituted rings.

Both selectors yielded poses on 9/9 enrolled sites in each series. On the
distal PHE/TYR masks the perpendicular distance ranged from 0.042 to 0.178 Å;
axial RMSD ranged from 0.730 to 2.062 Å despite passing geometry. On the
three TRPs that distance was 1.013–1.063 Å and axial RMSD 0.070–0.229 Å.
These are associations across different residue types, not proof of cause.
Completion pins: `ring-chord-01` `0b4bf4547bb0e3624d48237f6453e02246732c82d76b88aad7971cc0ea1c3213`;
`ring-distal-01` `651704ab927977d8e7d3458158c28dd722ff712c035700044ead8af9fe6334d6`.

## Frozen follow-up: rotate about the observed distal axis

Use axial scaling only. Compare the two original face orientations to a
superset including +30, +60, +90, +120 and +150 degrees about the measured
axis from each face (12 directions per branch). Keep raw and rounded audits,
both exact anchors, tie breaks and selector unchanged. Always include all
offsets without thresholding on observed perpendicular distance. Reproduce
original pool-member digests in the nine-site diagnostic cohort. Separately
enroll all 12 sites of the original 1GCS/1HNG/1REI/2CPL study, not yet
examined with these distal masks. Reuse authenticated intrinsic branches;
retain refusals and lock both pool selections before scoring. Report best
available accepted RMSD only as a retrospective sampling diagnostic.
