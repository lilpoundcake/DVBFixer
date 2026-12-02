# Does an attractive contact term improve TRP selection?

Freeze one paired comparison on full source-preflighted 1GCS A42, 2CPL A121,
1REI A35 and 1HNG A7. The admission denominator is ten downloaded RCSB PDBs;
all four passing sources are enrolled. Exclusions: measured H (1BEB),
multiple models (1PFL), unresolved connection (1AZU), absent interior TRP
(1PCY), alternate locations (1TTA), nonidentity symmetry (1OVA).

Use the six-angle expanded starts and the existing raw/rounded acceptance
audits. Use identical eligible poses for three selectors: frozen overlap+χ,
cross-residue repulsion, and cross-residue attraction plus repulsion.
For each retained-context pair involving a generated atom use the existing
VDW radius sum divided by distance, raised to the sixth power, `x`. The
repulsive-only term is `max(0,x−1)²`; the full term is `x²−2x`. Thus the
repulsive force on the short-distance branch is identical. Sum over the same
nonbonded external pairs with no cutoff or fitted weights. Break contact
score ties by frozen total, objective, movement and label. This is a geometric
packing heuristic, not a physical energy or new eligibility gate.

Bind decisions before exact-name RMSD on rounded generated atoms. Preserve
all refusals and report the closest eligible pose retrospectively. Analyze
the five previously scored expanded TRP pools separately as historical
controls. No native-dependent parameter, retry, or public integration.
