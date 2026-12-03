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

## Results

For CG–CE2, median axial/fit RMSD was 0.2437/0.2434 Å (18/36 eligible
labels in each arm); for the distal masks it was 1.2987/1.2999 Å (30/36).
Neither case showed a site coverage advantage for least squares.

In the retrospective nine-site plane-sampling control, the original labels
were reproduced byte-for-byte before scoring. The expanded selector improved
four sites, worsened two and left the three TRPs unchanged. Median selected
RMSD was 1.299 → 0.286 Å. The prospective distal-mask transfer returned
selections on all 12 sites in both arms. Five improved, three worsened and
the four TRPs were unchanged; median 1.672 → 0.249 Å. No extra TRP
orientation passed both audits in either cohort.

| Transfer site | Sparse selected | Expanded selected | Closest eligible expanded |
|---|---:|---:|---:|
| 1GCS PHE5 | 2.339 | 0.149 | 0.149 |
| 1GCS TYR6 | 1.787 | 2.146 | 0.145 |
| 1GCS TRP42 | 0.052 | 0.052 | 0.052 |
| 1HNG PHE21 | 1.782 | 1.067 | 1.067 |
| 1HNG TYR76 | 1.603 | 0.409 | 0.148 |
| 1HNG TRP7 | 0.054 | 0.054 | 0.054 |
| 1REI PHE62 | 2.220 | 2.357 | 0.223 |
| 1REI TYR32 | 1.965 | 0.341 | 0.227 |
| 1REI TRP35 | 0.104 | 0.104 | 0.104 |
| 2CPL PHE7 | 1.742 | 2.400 | 0.072 |
| 2CPL TYR48 | 1.407 | 0.158 | 0.158 |
| 2CPL TRP121 | 0.086 | 0.086 | 0.086 |

Units Å; rounded exact names, no superposition. Retrospective diagnosis:
on the *same* selected pose, take the smaller error under original labeling
or a single simultaneous CD1/CD2 and CE1/CE2 exchange. This secondary measure
improved on all 6 control and 8 transfer PHE/TYR sites, even the five
primary losses; it never permutes an observed anchor or a TRP atom. In
particular, expanded 2CPL PHE7 scored 2.400 Å exact and 0.072 Å under the
exchange. Thus a poor exact-name result can reflect which named side of the
phenyl ring was selected. It does not always mean the ring plane is wrong.
Neither selections nor primary scores were revised.

An additional retrospective check on these 14 deposited PHE/TYR residues
found CA–CB–CG–CD1 χ2 in [−90°,90°) on 12/14. The exceptions were 1AKI
PHE3 (+90.9°) and 1REI PHE62 (−95.9°). An angular naming convention cannot
guarantee the deposited exact names even with a perfect physical pose.
No convention was used in selection or used to relabel an output.

Pins under `tmp/chemical-reconstruction-cycle-solver-v1/`:

- `distal-planes-control-01/complete.json`: `e5516e4889513c9fe98ef434c32b34bf0be873844bafd9158136f187baff646a`
- `distal-planes-transfer-01/complete.json`: `4408af60c248a5918f8719cab68ee2521d3afd125be185eadd78db25c8a4b8a0`
- `distal-planes-same-pose-exchange-01.json`: `c9dd095af11bf4726025a76fe6c3e08a5d402fe89c86977f934fc4278f9ac850`
