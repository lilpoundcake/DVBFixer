# Synthetic rigid-ring / flexible-linker placement v1

Freeze before execution, baseline `d79598a`. This is a geometric unit profile,
not the S1 chemical SourcePlacementView: no PDB, chemistry/state selection,
native coordinates, H atoms or source chirality claims. Use BOTH accepted raw
regular-six bodies from the FT1 contact-v2 synthetic run, independently read
back against its authenticated input (`cc8485ada5bd7cad72611e8cbea731d12cbbc71a484c5cffefe61992e65e4d36`)
and manifest (`c7a99f7b144673b9a279031614bb2b61587da7ac0e2f1ad6207d995e5d69aa01`).
Never initialize from a desired placed pose.

The ring is nodes 0–5, flexible linker 6, fixed atoms A/B/C/opaque = 7–10.
In world Å, O=A=(3,-2,1), B=(3,0.7,1), C=(3,-2,5). Frame columns e1, e2,
e3 are AB unit, normalized orthogonal component of AC, and their cross product.
Opaque world position: clear `(10,5,8)` or blocked `(3,-0.65,1)` (AB midpoint).
The only additional bonds are 0–6, 6–7, 6–8, target 1.4 Å. Retain all ring
metrics and all new neighbour angles: 7–6–8 = 150°, 0–6–7 and 0–6–8 = 105°,
1–0–6 and 5–0–6 = 120°. No further bonds or constraints. Include EVERY pair
involving a generated atom except graph distances one and two. No distance crop.

For each body/case use all eight S1 §6 starts, sign + then −, k=0..3. Use
six pose variables and three independent linker coordinates in the anchor
frame. Use raw-body recentering, proper seed rotation and exponential map,
weighted Dirichlet linker seed and offset, and the original source-frame cube,
as in [S1 §§6–7](chemical-reconstruction-topology-s1-v1.md). Here L and every
incident target length equal 1.4. No seed clipping, retry or native selection.
Objective includes all normalized bond/angle deviations and separation deficits;
hard rows exclude invariant rigid terms after auditing them. Hard separation
rows are (distance−0.7)/0.7; two-sided cube rows are 8±coordinate in Å.
Inherit SLSQP, 2-point Jacobian, workers=1, maxiter=600, ftol=1e−10,
finite_diff_rel_step=1e−6 and 100000 combined objective/inequality callbacks.
No mandatory success fraction.

Accept only solver success and independent raw AND world-rounded (0.001 Å)
bond (0.10 Å), angle (12°), separation (0.7 Å), cube, rigid transport and planar
shape audits. Test shape in the transported body basis, no fitted plane.
Raw transport max error 1e−10 Å, proper rotation errors ≤1e−10; rounded output
must match rounded raw transport. Fixed coordinates never enter the variable
vector or rounding operation. Keep every seed, outcome, return and reason
in a fresh exclusive directory. No combining these labels into independent
protein samples. No selection necessary for a feasibility control.

Independent negative certificate: whenever both linker–anchor lengths are
≤1.5 Å, the mean of their squares equals the squared linker–midpoint distance
plus 1.35². Thus the linker is at most sqrt(1.5²−1.35²) ≈0.654 Å from the
blocked opaque atom, below 0.7 Å. Do not feed this proof into starts or solver.
Record any failure of the clear control as found; do not tune the protocol.
