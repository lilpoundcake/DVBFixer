# FT1 contact predicate v2 — prospective synthetic audit

Baseline: `64d2932`. The unit is a supplied convex face pair, not a reconstruction
request. Evaluate every bounded-face pair, including non-neighbours. For the
finite binary64 coordinates being judged, compute the sign of the projected
interval overlap on each edge normal exactly. A zero width is boundary contact;
a negative width is separation; interiors overlap only when all widths are
positive. Use one common power-of-two denominator and integer dot products.
No ambiguous floating-point filter, epsilon, averaging or coordinate changes.

The separate v2 audit inherits all other shape predicates and their bounds;
do not override a failed convexity check or forgive crossings, coincident
identities, containment, small margins or wrong exterior orientation. Retain
the FT1 bounds of 16 block nodes and 14 bounded faces. Preserve v1 code, reader,
unit records and both original refusals. The v2 result is a shape audit only:
no SLSQP call, reconstructed structure, optimizer acceptance or publication.

Before any revised run: check the two saved synthetic three-face orientations,
edge and point contact, one-representable-step overlap and gap, coincident or
contained polygons, a non-parent overlap and a failed non-contact predicate.
Only the interior-disjointness field may differ in the shape report. A
subsequent numerical profile using this result would need its own binding,
controls and approval; this audit authorizes no protein trials.
