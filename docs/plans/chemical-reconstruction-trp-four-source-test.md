# Four new TRP sources: fixed-family selector and ring orientation sampling

The original prospective 1A3N/1DQJ experiment had no eligible sources. Do not
replace those two refusals. For a separate new series, enroll the first interior
chain A TRP in 1MBN (7), 2CAB (5), 2PTN (51) and 1PHT (55). Full RCSB PDB
downloads are pinned in the runner. Only atom inventory/alternate-location
metadata was inspected for enrollment. No structure edits, alternative sites
or replacements. Other downloaded metadata controls are not experimental cells.

1. Repeat the previously frozen geometric-start and χ1-selector test on all
   four, with the same full context, constraints and paired source-only choices.
   Record empty pools and refusals separately from selected RMSD.
2. Independently of stage 1 outcomes, on the same admitted sources and verified
   intrinsic bodies compare the original accepted pool to a superset: retain
   each original label exactly and additionally rotate the entire named indole
   about CB→CG by +30, −30, +60, −60 and +90 degrees. Both original ring plane
   orientations are retained. The axis passes through CG; leave CB fixed.
   No optimizer, native-dependent angle, atom permutation or acceptance change.
   Select by the same frozen overlap+χ, overlap-only and χ1-family-first
   rules. Do not modify stage 1 decisions. Bind all selections before scoring.
   Report best available accepted RMSD only as a retrospective sampling
   diagnostic; never use it to pick a pose, library or angle. No new public
   capability or licensed table distribution.

The frozen four-source run (`f05b21e`) scored **0/4**. 1MBN had unresolved
connection chemistry; the enrolled 2CAB TRP5 was the first residue, not
interior (an enrollment error); 2PTN had unsupported occupancy; 1PHT had
measured target hydrogens. Neither selector nor ring sampling was evaluated.
`trp-four-source-01/complete.json`: `e86538b10f9672d45059572b56250f929d9c23de431707c16cf50916f6548ffe`.

**Separate preflight cohort.** Ten additional unedited RCSB sources were
screened through masked request construction, source binding and backbone
extraction without generating any pose or measuring RMSD. Enroll all five
passing sources: 1IGD TRP48, 1LZ1 TRP28, 1LZA TRP28, 1SHG TRP41 and 2LZM
TRP126 (all chain A). The two lysozyme TRP28 cases are related; do not count
them as independent folds. Preflight exclusions: altloc (1B9O, 1TEN),
measured target H (1FNA), unresolved chemistry (1L63, 1WLA).
Use the two pools and three selectors above without changes. Report both
scored/enrolled and scored/screened. The runner pins the full preflight ledger.
