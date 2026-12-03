# Fixed CG/CD1: does least squares improve on axial scaling?

Prospective for this mask and method pair, not necessarily new proteins to
all prior studies. The preflight ledger is pinned at `ff18e92bbd094070dca95f294a623d02d9c421d8e2e09ca1e529143bdb3cd423`.
Include all nine admitted sites: 1CTF PHE54; 1CSP PHE9 and TRP8; 1PGB
PHE30, TYR3 and TRP43; 1AKI PHE3, TYR20 and TRP28. All chain A. Keep
the three absent interior residue types in the screening denominator (12).

On each site, build and authenticate one set of qualified intrinsic bodies.
In their shared CG→CD1 edge frame compare (a) scaling the parallel coordinate
by observed/template length, preserving the perpendicular coordinate and
running no placement optimizer, and (b) the unchanged [least-squares fit](chemical-reconstruction-observed-edge.md).
Both include the TYR hydroxyl in the same transformation, embed both face
orientations, preserve all observations, use identical raw/rounded eligibility
and apply the same overlap+χ selector and tie-break definitions. No retries,
replacements, or tuning. Record site and label coverage in each arm. Bind
both decisions before evaluating exact-name fixed-frame RMSD on the identical
rounded distal atoms. Report paired per-site differences only where both
arms score; no imputed scores for refusals.

## Results (frozen revision `5ae3ebf`)

Both arms scored **9/9 enrolled sites (9/12 screened)**, with 18 of 36 poses
eligible in each arm (two of four on every site). Rounded distal exact-name
RMSD in Å:

| Site | Axial scaling | Least squares |
|---|---:|---:|
| 1AKI PHE3 | 0.3212 | 0.3204 |
| 1AKI TYR20 | 0.0783 | 0.0799 |
| 1AKI TRP28 | 0.2357 | 0.2325 |
| 1CSP PHE9 | 0.1874 | 0.1875 |
| 1CSP TRP8 | 0.4603 | 0.4563 |
| 1CTF PHE54 | 0.0754 | 0.0750 |
| 1PGB PHE30 | 0.1592 | 0.1578 |
| 1PGB TYR3 | 0.2466 | 0.2401 |
| 1PGB TRP43 | 0.1536 | 0.1379 |

Fit improved seven paired scores and worsened two. The median paired change
(fit minus axial) was −0.0014 Å; the largest absolute difference was
0.0156 Å at 1PGB TRP43. Median RMSDs were 0.1874 and 0.1875 Å. Thus this
cohort does not show a coverage advantage or a large typical coordinate
gain from running the placement optimizer once both named anchors are known.
This is not a statistical equivalence test or evidence about other anchor
patterns. Constructor-free readback rechecked all 72 poses, the 18 selections
and their exact-name RMSDs. `edge-transfer-01/complete.json` SHA-256:
`0488d09bcfdad25855589d17905adfe6241b13a51bc0d38cc2d194314aae3204`.
