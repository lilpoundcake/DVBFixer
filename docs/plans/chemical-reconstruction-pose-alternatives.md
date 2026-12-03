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

### Historical controls (not prospective evidence)

The frozen role rule recovers both motivating examples in the earlier pools:
1HNG TRP7 has 3.630 Å primary and 0.201 Å best returned; 2LZM TYR18 has
5.342 Å primary and 1.944 Å best returned. The latter was missing from
the plain top three. Seven of ten original control sites and four of twelve
packing sites had a closer returned alternative. Median primary/best returned
was 1.846/0.595 Å and 0.869/0.722 Å respectively. These controls reuse the
very pools that motivated the two roles; they do not establish transfer.
Historical `complete.json` pins: control
`39d67436d4b66003f0dfe90495ba4f6b0535dbd7269d139cf274a61d640784eb`,
packing `06ed0e924122c124267e208b0dbe7df3befd2835cc3a481b022f07ede6ec74f8`.
