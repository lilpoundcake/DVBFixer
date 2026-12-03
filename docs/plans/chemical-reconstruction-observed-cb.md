# Deposited Cβ retained: paired aromatic reconstruction

Enroll all twelve previously scored aromatic sites in the four packing
sources (1GCS, 1HNG, 1REI, 2CPL), without replacements. Use the same exact
identities and source pins as the [packing comparison](chemical-reconstruction-trp-contact-packing.md).
New mask, not new proteins: remove only CB from each previous withhold mask.
The initializer must take CB from fixed observations, never idealize or
emit it. Retain all other observed atoms and validate exact masked-source
transport. Start angles, intrinsic qualification, raw and rounded geometry,
global-L and independent placement audits, and frozen overlap+χ selector
remain unchanged. No optimization, retries or alternate selector.

Lock selections before reference access. Primary endpoint: exact-name
fixed-frame RMSD on rounded generated atoms only (6 PHE, 7 TYR, 9 TRP).
Re-score the already selected whole-sidechain pose on precisely those same
atoms, excluding its generated CB. Record raw RMSD, coverage over twelve
sites and refusals separately. Observed CG or other ring atoms are outside
this experiment.

## Results

All 12 selected poses passed both audits before and after rounding, with
unchanged observed coordinates (including CB). Independent readback verified
pool decisions, exact masked-source transport, geometry and both endpoints.
Rounded exact-name RMSD in Å, on identical distal atoms in both arms:

| Structure | PHE whole → fixed CB | TYR whole → fixed CB | TRP whole → fixed CB |
|---|---:|---:|---:|
| 1GCS | 0.300 → 0.224 | 1.854 → 1.851 | 0.717 → 0.722 |
| 1HNG | 0.981 → 0.996 | 2.127 → 2.174 | 3.827 → 3.813 |
| 1REI | 0.896 → 0.698 | 1.824 → 0.532 | 1.078 → 1.061 |
| 2CPL | 0.822 → 0.727 | 0.884 → 0.848 | 0.397 → 0.306 |

Nine improved, three worsened. Cohort medians were 0.938 → 0.788 Å;
median within-site change was −0.026 Å. The largest gain was 1REI TYR32;
1HNG TRP7 remains far from the deposited orientation. These are twelve new
masks on previously evaluated sites, not evidence for partly observed rings.
Frozen code `873a49d`; `aromatic-fixed-cb-01/complete.json` SHA-256
`23b5759bbb67c04419cf900680259743128c20acabce09fac2a642bfd1270f57`.
