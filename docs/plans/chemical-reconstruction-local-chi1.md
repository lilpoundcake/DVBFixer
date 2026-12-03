# Does finer χ1 sampling around an existing selection improve it?

Freeze two series, keep them separate: (1) ten whole-sidechain PHE/TYR poses
from the phenyl naming replication, including the 2LZM TYR18 wrong-family
control; (2) all twelve PHE/TYR/TRP sites from the earlier contact-packing
study, using its original overlap+χ winner, not its attractive-well winner.
These are new local searches at previously scored sites, not new proteins.
Use original atom names. Once a geometric pose has been selected, retain it
exactly and add four local χ1 offsets, −30, −15, +15, +30°, about CA→CB.
Do not vary χ2 or the intrinsic body, change CB, fit observations, retry or
change family based on deposited coordinates. Repeat independent raw and
rounded geometry, transport, shape and global-L audits. Use the same frozen
selector; lock choices across the series before RMSD. Report exact-name
selected RMSD and best eligible local RMSD (diagnostic only). No post hoc
phenyl naming convention.

At frozen revision `be63944`, all five poses were eligible at every site.
The ten controls yielded five improved, three worsened and two unchanged
selections. 1LZ1/1LZA PHE3 both chose −15° and improved in exact-name RMSD,
but 2LZM TYR18 chose −30° and worsened from 5.342 to 5.750 Å; even its
closest local pose was 4.624 Å. The twelve packing sites yielded four improved,
one worsened and seven unchanged. Median selected RMSD was 0.869 → 0.794 Å;
the median closest eligible local RMSD was 0.415 Å (diagnostic, not achieved
selection). Notable changes: 1REI TRP35 1.023 → 0.278 Å, 1REI PHE62
0.830 → 0.386 Å; 1GCS TYR6 1.734 → 1.786 Å. Readback reproduced offsets,
geometry, decisions and exact-name RMSDs for all 110 candidates.
Control/transfer `complete.json` SHA-256:
`6484f99978bec06692dc89281f5c79f12177d8bc555f0844c4139d3f01829a4d`,
`3b6772f99d070001f298784790c6fc21e3c9870c328b670d5d0e8cf17c83e905`.

**Separate read-only shortlist diagnostic:** on the earlier whole-sidechain
parent pools (same ten and twelve sites), compare the original one winner
to the three lowest frozen scores and to up to three representatives of
distinct seeded χ1 values in score order. No new poses or re-selection of
the top prediction. Prebind lists before measuring the best exact-name RMSD
available within each list. This upper bound cannot be reported as achieved
single-pose accuracy.

Benchmarked against the unchanged parent winners. On the ten controls,
median single/best-of-three/best-of-three-distinct-χ1 RMSDs were
1.846/0.595/1.846 Å. On the twelve packing sites the corresponding medians
were 0.869/0.722/0.869 Å. The ordinary top three contained a 0.201 Å
1HNG TRP7 pose (single 3.630 Å); distinct-family selection missed it.
Conversely for 2LZM TYR18 the ordinary top three remained at 5.342 Å,
but the distinct-family list contained a 1.944 Å pose. This is potential
alternative coverage only: neither strategy identifies the more accurate
item without a separate selector. No change to single-pose outputs.
Pins: `chi1-shortlist-control-01` `c6bbb27ba3dc07c5a19a6dcb392e45c482a5e31441e02029626a0f8a0441a3fc`;
`chi1-shortlist-transfer-01` `176e3885593404bef63ff4a80e0ebf37847a7e8644231846fb9f10ab6e708033`.
