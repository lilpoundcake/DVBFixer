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

Summing the full-well score by external residue reveals which contacts
changed. For 2LZM the largest decrease from frozen to well-selected pose was
against A/LEU121 (−12.71 of a net −31.61). In the two degraded selections
the largest decreases were against A/MET105 in 1LZA (−5.13, net −0.17) and
A/PRO54 in 1SHG (−6.78, net −5.64). These are dimensionless score
differences, not binding energies. All per-residue differences were retained
in `trp-packing-historical-01-residue-deltas.json` beside the run.

## Prospective TRP results

4/4 enrolled sites scored (4/10 screened); each selector saw identical
eligible labels. Repulsion alone returned the frozen choice throughout.

| Site | Frozen | Repulsive only | Full well | Closest accepted (Å) |
|---|---:|---:|---:|---:|
| 1GCS A42 | 0.682 | 0.682 | 0.682 | 0.682 |
| 1HNG A7 | 3.630 | 3.630 | 0.201 | 0.201 |
| 1REI A35 | 1.023 | 1.023 | 3.584 | 1.023 |
| 2CPL A121 | 0.377 | 0.377 | 0.377 | 0.377 |

Attraction rescued one independent selection, displaced an accurate choice
at another, and left two unchanged. Both frozen and full-well selectors
picked the closest accepted pose three times, on different sites. No
general superiority. Scalar readback reproduced both prospective and
historical results. `trp-packing-prospective-01/complete.json` SHA-256:
`248206158bcc66804fe371ddf288ef0547be9d7645fdd4edbf0bda150d18f1f7`.

## Predeclared transfer to phenyl rings

In the same four TRP-admitted sources enroll the first interior PHE and TYR
of each enrolled chain: 1GCS A5/A6, 1HNG A21/A76, 1REI A62/A32, 2CPL
A7/A48 (PHE/TYR). All eight passed masked-source preflight. These are new
sites in the same proteins, not eight independent proteins. Use the existing
unmodified geometric PHE/TYR starts (no six-angle TRP expansion). Fit no
score parameters. Compare the same three selectors within each accepted
pool; lock decisions before exact-name RMSD and secondary PHE joint symmetry
minimum on the same pose. Preserve zero-eligible pools in denominators.

All eight scored, with eligible label counts 16/12 (1GCS PHE/TYR), 12/12
(1HNG), 12/12 (1REI), 16/12 (2CPL). Adding attraction to repulsion changed
no selected RMSD here. Both external contact selectors differed from the
frozen exact-name RMSD only on 1GCS PHE5 (0.279 → 1.818 Å); with the
secondary joint phenyl exchange the same poses scored 0.2793 and 0.2791 Å.
For TYR, all selectors returned 1.734, 1.990, 1.707 and 0.827 Å in the
above site order, whereas the closest eligible labels scored 0.522, 1.217,
0.609 and 0.827 Å. In the first three cases OH errors on the frozen and
closest poses differed by less than 0.005 Å. The exact-name differences
cannot be attributed to displacement of the hydroxyl alone.
`packing-phe-tyr-01/complete.json`:
`91e660693f792ac89a65509e48629be78aca895a53e0ae07cd12a474fd877aa9`.

**External control (retrospective):** run the existing seeded PDBFixer heavy
baseline once on each of all twelve packing sites, using its unchanged
masked-source, Reference, seed-1-through-5 and transport policy. Compare
raw and rounded common geometry and rounded exact-name RMSD against already
locked selections. A returned coordinate set is not a geometry pass; preserve
all refusals and failed geometry. No retry or changes to packing decisions.
