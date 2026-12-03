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
