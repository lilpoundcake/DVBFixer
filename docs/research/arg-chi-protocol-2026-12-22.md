# Retrospective ARG χ audit — before evaluation

Use the 34 historical masks and the frozen arg-budget choices (10, 15, 40,
all clear), with no reselection or new structures. Verify the archive manifest
and fit hashes, historical manifests, source, parent and staged winner hashes.
Use parent coordinates only for evaluation. Require matching fixed N, CA, CB
and direct six-atom RMSD (minimum over NH1/NH2 exchange, no superposition)
within 1e-6 Å of arg-budget-results for every winner. Abort on discrepancies.

Measure successive quartets along N–CA–CB–CG–CD–NE–CZ on fitted coordinates
and parent. Pass each angle at absolute shortest circular error ≤40° (period
360°); cumulative k requires every angle through k. Report counts over 34
per budget. Separately tabulate first failed angle (or none) for the 17
ten-start masks with sym_available=0 (no passing pose within 1 Å).
Descriptive only; no change to RMSD, quality gates or selection.
