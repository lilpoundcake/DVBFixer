# FT1 exact-contact numerical unit comparison

Baseline `0a0925d`; synthetic inputs only. Use all nine inputs and every original
orientation in the [FT1 ledger](chemical-reconstruction-intrinsic-face-tree-controls-v1.json).
Compare to the nine manifest pins in the [v1 record](chemical-reconstruction-intrinsic-face-tree-unit-results.json).
One invocation per input in a new exclusive directory, no retries to improve results.

The new manifest kind is `private-FT1-synthetic-intrinsic-contact-v2`. Only the
global face-pair interior-disjointness decision at seed, raw and rounded audit
uses the [exact contact predicate](chemical-reconstruction-ft1-contact-v2.md).
The local one-face checks, scalar authority, tree/order, root search, gauge,
objective, constraints, SLSQP, callback and storage limits are inherited.
Require unchanged scalar input, runtime and plan bytes for matched comparisons.
Readers must explicitly select the profile; do not infer it from untrusted input.

Report seed disposition and findings, solver status, unrounded and rounded
findings separately for all 50 labels, including nonexecution. Record any
differences in the ten previously accepted outputs and both formerly refused
three-face starts. No required pass count. Retain all failed/interrupted data.
This tests intrinsic planar geometry, not placement, native accuracy or proteins.
