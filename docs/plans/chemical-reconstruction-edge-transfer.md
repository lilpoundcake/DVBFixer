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
