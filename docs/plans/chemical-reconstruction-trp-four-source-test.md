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

## Results at frozen revision `2671227`

Both pools yielded a selection for 5/5 enrolled sites (5/10 screened). The
table reports fixed-frame exact-name RMSD in Å on rounded generated atoms.
Overlap-only and frozen overlap+χ chose the identical label in **every** pool.
“Best” is a post-selection diagnostic over accepted labels, not a selector.

| Target | Eligible labels, original → expanded | Frozen, original → expanded | χ1 family first, original → expanded | Best, original → expanded |
|---|---:|---:|---:|---:|
| 1IGD TRP48 | 16 → 88 | 3.539 → 0.702 | 3.539 → 0.702 | 1.386 → 0.702 |
| 1LZ1 TRP28 | 12 → 78 | 0.901 → 0.901 | 3.705 → 5.523 | 0.901 → 0.901 |
| 1LZA TRP28 | 10 → 76 | 0.416 → 0.416 | 0.416 → 0.416 | 0.416 → 0.416 |
| 1SHG TRP41 | 12 → 84 | 0.863 → 0.863 | 0.863 → 0.863 | 0.863 → 0.863 |
| 2LZM TRP126 | 14 → 82 | 2.590 → 3.156 | 6.583 → 6.475 | 1.522 → 0.822 |

On matched pools χ1-family priority was worse twice and unchanged three
times, under both sampling schemes. The expanded angles improved the closest
available pose at two sites, but only 1IGD translated that gain into a more
accurate selection. There is no coverage gain or case here for giving χ1
family order precedence over retained-context evidence.

**Retrospective diagnosis only:** at 2LZM both the expanded winner and the
closest available pose have χ1 = −60°. Their χ2 values are −60° and +150°;
the latter ranked sixth, with higher overlap (1.857 vs 1.442 Å²) and a higher
χ penalty. Even perfect identification of the χ1 family alone would not
resolve this error. No selector was refit.

Evidence: `tmp/chemical-reconstruction-cycle-solver-v1/trp-screened-01/complete.json`,
SHA-256 `591fd5273c6f0ba4dc5a3f5571e8ad04a3eae586489cbf0553e447cd8eef24cc`.
Per-label 2LZM diagnostic: `trp-screened-01-2lzm-diagnosis.json` alongside
the run directory.

Constructor-free readback verified all 1,440 label-file digests against their
local pool manifests and reproduced the 30 decisions and all RMSDs across ten
pools. A separate descriptive check (`trp-screened-01-indole-oxygen.json`)
compared the expanded winner and closest pose to the nearest observed oxygen
outside the target. At 2LZM the NE1–O distances are 4.16 and 4.01 Å, and the
directions differ from the outward NE1 bisector by 95° and 109°, respectively.
Neither orientation points toward that oxygen. This does not support a simple
missing indole–oxygen hydrogen bond as the explanation at this site; it is not
a hydrogen-bond assignment or a prospective scoring test.
