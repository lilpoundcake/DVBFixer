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
