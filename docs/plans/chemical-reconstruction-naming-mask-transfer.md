# Does post-selection phenyl naming transfer beyond the distal mask?

Freeze two new masks at all ten admitted PHE/TYR sites in the
[original naming ledger](chemical-reconstruction-phenyl-naming.md), including
the previous non-improving 1RBP PHE9. No substitutions. Hold only CB and CG
of the sidechain fixed in the first arm, and withhold the entire sidechain in
the second. The latter must compute χ2 using generated CB and CG. Use the
published-in-branch geometric starts for each mask, two faces when CG is
known, eight labels when it is missing; no distal anchor, extra rotations
or optimization. Keep all branch refusals and raw/rounded eligibility gates.

Run the unchanged [−90°,90°) rule on the selected raw pose only. Report
strict exact-name rounded RMSD before/after, on the same generated atoms
within each mask. No reference-based tie break. As a sensitivity diagnostic
only, repeat the naming *decision* on the rounded but still originally named
pose. Record every disagreement, even if neither assignment would change any
coordinates. The rounded decision never replaces the raw one. Do not equate
cross-mask RMSDs: generated atom sets and available observations differ.

Both sparse masks returned ten accepted pairs. For fixed-CG exactly one
exchange worsened RMSD (1RIS PHE60, 0.667 → 2.029 Å); for whole exactly
one worsened it (1ROP PHE14, 0.454 → 1.791 Å). The other 18 outputs retained
their names. Raw χ2 in these idealized starts lies at ±90° to numerical
precision. Re-evaluating on rounded coordinates changed the three-way
decision label at five sites per mask; “neither” and “keep” both retain names.

**Separate pool expansion**, freeze before dispatch: same ten sites and both
masks, using each verified parent's raw intrinsic ring. Keep both original
faces and add +30, −30, +60, −60, +90 degree rotations about CB→CG as in the
prior TRP initializer; carry TYR OH with its ring. Require byte-identical
original member files within each superset. Freeze geometry before naming
and apply the identical raw χ2 rule even to near-boundary winners; no new
threshold, fallback, reclassification or score-based rotation. Report paired
effects of sampling (original names) and naming (same expanded pose), and
preserve failures. These are new orientation pools on the same masks and
proteins; do not present this as an independent-protein replication.

All twenty expanded cases were scored and the sparse labels reproduced
byte-for-byte. Without naming, expanding the pool improved/worsened 1/2
fixed-CG selections and 1/3 whole selections; other rounded RMSDs did not
change. With an expanded pose fixed, naming improved/worsened 2/1 fixed-CG
and 2/2 whole cases. Median original → named RMSD was 0.387 → 0.231 Å
for fixed-CG and 0.580 → 0.678 Å for whole. At 1RBP PHE9 even a
non-boundary exchange worsened the expanded fixed-CG result 0.704 → 2.017 Å.
Four run pins (in order sparse fixed-CG, sparse whole, expanded fixed-CG,
expanded whole): `ab586bb0cbe60308f73da8cbba21270e3cfe27ded2f5da8a0656c1b4ed7ca82e`,
`e129bfe02562e99d2a01b784390f1461a356e1bbbf72ecee0084164554e0d38d`,
`13ba7ce47064b29c02b3c55b0580a9e556a60f176ae27eac549790e65aa15231`,
`1cd97b0cae64de2980e091d1f18371401476e0d01e5edfb7813e6dd00d4e2dc9`.

**Separate numerical diagnostic.** Translate all atoms by (10,−7,3) Å or
rotate 45° about each global axis in turn. At least one transform changed
the actual swap/no-swap on 5/10 sparse sites in each mask and 3/10 expanded
sites in each; none on the ten initial distal cases. No transform changed
the underlying relative geometry. Raw-angle classification is not stable at
these constructor-imposed ties.

## Frozen precision-guard replication

The sign of cos(χ2) is the sign of `(x×y)·(z×y)` for x=CA−CB, y=CG−CB,
z=CDi−CG. Bound the change in each bond difference by √3 × 0.001 Å for
arbitrary ±0.0005 Å per Cartesian coordinate per atom. Propagate via the
triangle inequality for cross and dot products. The research implementation
uses exact rational operations and upper bounds on norms. Exchange only if
the original sign is provably negative and the exchanged sign provably
positive; otherwise keep names and record both signs (0 = undetermined).
This protects a decision from PDB quantization ambiguity; it cannot establish
which names a depositor used. No empirically fitted angular tolerance.
Retrospectively all sparse sites were undetermined, vs 7/10 expanded fixed-CG,
6/10 expanded whole and 1/10 initial distal. Do not revise previous outcomes.

Prospectively enroll both PHE and TYR from the five proteins that passed the
previous independent TRP preflight: 1IGD 35/8, 1LZ1 3/20, 1LZA 3/20,
1SHG 52/13, 2LZM 4/18, all chain A. Both lysozyme structures are related.
All ten pass the exact new masks. Test the distal mask with the original
expanded distal-axis library and the whole mask with the expanded CB–CG
library. No replacement or sparse rerun. Lock original, half-open-rule and
guarded choices and gate geometry before reference measurement; retain all
three strict exact-name endpoints. Compare naming within each mask, not the
two medians across different generated atom sets.

Distal-mask replication: all 10 sites passed, with identical guarded and
unguarded choices. The five exchanges yielded **one improvement, four losses**;
five unchanged. Median original → named RMSD was 0.161 → 2.138 Å. This
reverses the earlier ten-site result. In a separate post-selection diagnostic,
the same named poses had symmetry-minimum RMSD 0.063–0.371 Å. Of the four
harmful exchanges, two deposited χ2 values were outside the interval (1LZ1
PHE3 −98.75°, 2LZM TYR18 +92.03°); two were inside (1IGD TYR8 +86.13°,
1SHG TYR13 −86.79°). Quantization stability on the model does not establish
which side of the boundary the measured residue occupied. No interval or
guard was tuned after scoring.
`phenyl-name-replica-distal-01/complete.json`:
`2e9c1d0fc5485e762fd80fa9d5fb81ca8cba3b51194a62209c6e1b8a9adc7250`.

Whole-sidechain replication also scored 10/10: one exchange improved 1IGD
PHE35 (1.977 → 0.940 Å), nine unchanged, both naming arms identical.
Median RMSD 1.846 → 1.790 Å. At 2LZM TYR18 the selected pose was still
5.342 Å even after accounting for ring-side symmetry; the best eligible
pose under that secondary measure was 0.965 Å (χ1 +60° versus the winner's
−60°, deposited +69.6°). At 1LZ1/1LZA PHE3 the best available poses were
1.008/1.228 Å even with symmetry; their χ1 was −60° compared with deposited
−81.1°/−83.8°. Sampling within an already selected family and choosing the
right family are distinct issues. No reference was used to change decisions.
`phenyl-name-replica-whole-01/complete.json`:
`6864d42a80a6ea3bae6691dc7f80259de4d49060dec37663c8b579f3ced7aa01`.
