# One primary prediction with up to two labeled alternatives

Private prospective study, no change to default or public output. Screen the
first interior PHE/TYR/TRP of the first ATOM chain in eight full RCSB sources.
Enroll all eight admitted sites: 1PYP A/PHE29, TYR2, TRP52; 1B0O PHE82,
TYR20, TRP19; 1TRI PHE28, TYR101 (exact chain IDs in the pinned ledger).
Other screens: 1ALC/1TLD/1GKY unresolved connections, 1CRB nonidentity link
symmetry, 7RSA alternate locations or absent TRP, 1TRI TRP broken/ambiguous
ports. No outcome-based replacement. 1ALC transport timeout was recovered
before enrollment; its original scientific input was not modified.

Use the whole-sidechain masks, geometric starts with the existing six ring
angles, no placement optimization and no post-selection name exchange.
Keep the frozen overlap+χ winner as primary. In score order add (if present)
one other named χ2 orientation in the same χ1 family and one pose in a
different χ1 family. Quantize seeded torsions to nearest 30° modulo 360°
for this classification only. Do not fill missing roles with duplicates.
A named phenyl flip can represent an alternative assignment of a similar
geometry; never claim all alternatives are physically distinct conformers.
Use only already accepted raw/rounded geometry. Bind labels, coordinate
payloads, pool digests and plain top-three score controls before reference
access. Report strict rounded exact-name RMSD of the primary and each
alternative, plus the best returned and best plain top-three as retrospective
upper bounds on coverage only. No reference-based choice or confidence score.
