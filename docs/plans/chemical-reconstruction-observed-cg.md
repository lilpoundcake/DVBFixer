# One observed ring atom: CG anchored aromatic placement

Freeze all twelve sites of the [fixed-CB study](chemical-reconstruction-observed-cb.md).
Hold CB and CG fixed. Reuse its authenticated intrinsic ring bodies, never
its selected poses as starts. Put the named body CG on observed CG and use
the observed CB–CG axis and CA–CB direction to orient it. The measured axis
removes the need for four χ1 guesses. Keep the two original face orientations
and previous χ2 offsets; carry the TYR hydroxyl with the body. No optimization.

The private adapter uses a complete intrinsic body, checks coincidence with
the deposited CG within 1e-10 Å, then independently audits the assembled body
with the exact observed CG and the true generated-only return on its own
masked request. Retain the strict previous placement audit as an additional
gate. Preserve the existing generic partial-ring refusal; no other observed
ring pattern is admitted by this experiment. Keep failed sites in the twelve.
Lock the frozen overlap+χ winner before scoring. Compare rounded exact-name
RMSD to the previous fixed-CB winner on the same distal atoms (5/6/8 for
PHE/TYR/TRP). No replacement sites, retuning or implicit movement of CG.
