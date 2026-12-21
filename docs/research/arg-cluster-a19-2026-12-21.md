1SRL A19, private prospective rule for the saved fine grid

Use every saved pose-*-run-1/prepared.pdb (1995), sorted by numeric ID.
No vacuum scores, reference coordinates or readback filtering in clustering.
Use fixed-frame RMS distance in Å over NE CZ NH1 NH2, minimizing over
NH1/NH2 exchange. Seed with the zero-angle pose (977), then repeatedly
add the farthest point from the nearest seed to reach nine. Assign each
point to its nearest medoid and update each nonzero slot to minimize
the sum of within-cluster distances. Keep 977 fixed. Iterate to stability.
Break seed/update ties by lower pose ID, assignment ties by earlier slot.

Freeze members before reading the saved baseline list. Score the union once
with existing default ff19SB/OBC2 rank and independent baseline_readback,
ascending baseline IDs first, then ascending new IDs. No backfill. Lowest
passing energy per arm wins, lower ID breaks ties. Freeze before opening
the parent. Report six-atom symmetry RMSD and all strict sub-1 Å hits in
the pool, their slots, representatives and distances. For retrospective
diagnosis only, score omitted hits with the same baseline background and
compare to both winners, without changing either panel.
