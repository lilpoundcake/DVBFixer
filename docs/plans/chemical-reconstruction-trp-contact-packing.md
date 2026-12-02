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

## Retrospective controls

The attractive term selected the closest accepted 2LZM pose (0.822 Å);
both frozen and repulsive-only picked the same 3.156 Å pose. This is a
diagnostic recovery on the site that motivated the test. Elsewhere packing
did not uniformly preserve good choices. Rounded exact-name RMSD in Å:

| Site | Frozen | Repulsive only | Full well | Closest accepted |
|---|---:|---:|---:|---:|
| 1IGD A48 | 0.702 | 0.702 | 0.702 | 0.702 |
| 1LZ1 A28 | 0.901 | 0.901 | 0.901 | 0.901 |
| 1LZA A28 | 0.416 | 0.416 | 0.695 | 0.416 |
| 1SHG A41 | 0.863 | 4.013 | 1.361 | 0.863 |
| 2LZM A126 | 3.156 | 3.156 | 0.822 | 0.822 |

`trp-packing-historical-01/complete.json` SHA-256:
`6e298bff9bd0653642cf82666e72870d67a72a13949109dffe60178e82a85744`.
