# ARG start selection and water orientation

Private follow-up to the [contact-ranking trial](contact-ranking-2026-12-22.md).
The same 18 development, ten transfer and six later masks were reused.
The separate 24 deposits remain sealed. Two experiments are kept separate:
automatic-platform preparation for start selection and paired CPU structures
for water orientation. No public `prepare` or `zbs` change.

## Selection protocol

The [driver](../../scripts/shortlist_trial.py) rebuilds the initial 81
CCD poses from each masked PDB. Only initial poses clear of crystal
overlaps, including self images, are eligible. Sort by initial steric
score then numeric CCD index. Freeze ordered lists before opening archived
refinements. No replacement after a failed refinement.

* **five**: first five. This is the previous `refined_bonus` control.
* **rescue**, primary comparison: keep the first three, then choose two
  from all remaining clear poses maximizing initial radial enrichment
  minus 0.5 times initial steric energy.
* **spread**: keep the first three and greedily choose two from ranks
  4–15 maximizing minimum direct symmetric RMSD to selected starts.
  Update distances after the fourth choice. Ties follow steric order.
* **fifteen**: first 15. This changes the search budget.
* **prior**, separate retrospective comparison: nearest periodic χ1–4
  bins of the [original training set](arg-pilot-training-2026-12-21.json),
  one vote per ARG, 161 sites from 28 verified structures. Choose five
  by `log(1 + count) − 4 × initial steric`, ties by numeric index.
  Only 38 of 81 bins were occupied. No PyRosetta tables were used.

The final rule is unchanged: refined radial minus four times the final
objective plus twice the analytical H–oxygen matching count. Take the
highest score among passing starts, ties in shortlist order. Input poses
and generated H are independent of the held-out coordinates. Reuse
refinements from the [exhaustive sweep](ccd-ranking-2026-12-22.md);
freeze winners before comparison with the parent or downstream metrics.
The experimental panels themselves have been studied repeatedly.

### Heavy-coordinate results

[Ordered attempts](shortlist-attempts-2026-12-22.csv) ·
[Winners](shortlist-winners-2026-12-22.csv) ·
[Independent heavy audit](shortlist-heavy-2026-12-22.csv) ·
[Prior control](shortlist-prior-2026-12-22.csv)

| Arm | Passing steps | Masks with close pose | Close winners | Median error Å |
|---|---:|---:|---:|---:|
| five | 145/170 | 15 | 11 | 1.405 |
| rescue | 141/170 | 14 | 11 | 1.268 |
| spread | 122/170 | 15 | 12 | 1.268 |
| fifteen | 366/510 | 19 | 14 | 1.161 |
| prior | 142/170 | 14 | 11 | 1.405 |

Close means ≤1 Å over the six deleted atoms without superposition,
allowing NH1/NH2 exchange. All five arms returned 34 winners. No winner
reached the threshold with exact names. For these inputs all selected
starts lay within the first 15. The union contains 510 starts; 75 failed
severe clashes alone, 52 images alone and 17 both. All 366 passing
coordinates have distinct staged digests.

Among the 221 additional passing fits beyond five, minimum direct
symmetric RMSD to any passing five-start candidate on the same mask
was 0.781 Å across the set (median 1.836 Å). None converged to within
0.5 Å of a control candidate. This comparison does not address redundancy
among the extra fits themselves.

Of the two additional starts per mask, 53/68 passed for five, 49/68
for rescue and 30/68 for spread. Their respective median steric ranks
were 4.5, 6 and 12; median starting penalties 13.39, 15.10 and 50.91.
Spread gained 1A8Q but lost the available close pose at 1IHB. Fifteen
gained 1A8Q, 1ALB and 1TIG. The larger list still missed close poses at
1CHO, 1OPA, 1QAU and 1VFA, and selected a distant pose despite a close
alternative at 1A32, 1GBS, 1GVP, 1IHB and 1RHB.

The critic verified all 2,754 archived keys and 247 overlapping fits.
Independent scores for all passing entries among the four main arms
agreed within 2.85 × 10⁻¹⁴. All 1,020 ordered entries and 136 winners
matched, including failure reasons and digests.

An independent check of the prior recovered all 161 votes and 68 lists
(prior and control), with 287 passing scores agreeing within 7.2 × 10⁻¹⁵.
The prior changed seven lists and four winners. It improved heavy error
at 1A32 and 1A19 and worsened it at 1VFA and 1WBA; all four remained
above 1 Å. No training ID or input digest overlapped directly. Related
proteins remain a concern; omitting both flagged groups left heavy
hits unchanged at 8/25. The small joint frequency table offers no
demonstrated advantage here.

### Automatic preparation and analytical target H

[All 366 readbacks](shortlist-all-2026-12-22.csv) ·
[Paired results by panel](shortlist-summary-2026-12-22.csv)

148 preparations were reused after digest and protocol checks (145
from the previous five-start audit, three from the earlier ranking
trial); 218 were run fresh. All 145 controls matched on readback.
All 366 published; 23 failed broad geometry, 192 passed quality and
18 poses on 17 masks were full hits. Quality requires broad admission,
target H geometry and zero expanded local severe nuclear Probe contacts,
including HB2/HB3. A full hit additionally requires symmetric RMSD ≤1 Å.
The attainable count uses the reference only after selection and counts
each mask once if any passing candidate yields a full hit.

| Arm | Broad | Quality | Attainable full | Selected full |
|---|---:|---:|---:|---:|
| five | 34 | 31 | 13 | 10 |
| rescue | 34 | 31 | 12 | 10 |
| spread | 34 | 30 | 13 | 11 |
| fifteen | 34 | 31 | 17 | 13 |
| prior | 34 | 31 | 12 | 10 |

The primary rescue comparison was flat. Spread gained 1A8Q but lost
quality at 1ALB (seven expanded contacts). Fifteen retained all ten
control hits and gained 1ALB, 1TIG and 1A8Q. All gains came from
development (1→4/18); transfer stayed at 4/10 and the later six at
5/6. Excluding both related groups gave 7→10/25. Seven winners moved
closer and three farther: 1BFG 1.834→1.902, 1VFA 3.055→4.462 and
1WBA 3.177→4.564 Å. All exact-name hit counts remained zero here.
Fifteen missed attainable full hits at 1A32, 1IHB, 1GBS and 1GVP.
At 1B8E and 1RHB the close heavy candidates failed quality.

Only four historical legacy controls passed broad admission on the
same masks. On those four the median symmetric errors were 5.636 Å
for legacy, 3.628 for five and 1.383 for fifteen. This subset and the
development-only gains cannot establish superiority on new structures.
Automatic H placement was not replicated across all 366 poses.

### Live computation

[Timing records](shortlist-live-2026-12-22.csv) cover the six later
masks, one warmup per arm and two rounds reversing order within each
mask. All 390 attempted fits including warmups reproduced the sealed
digests, reasons and scores. Median milliseconds from masked bytes to
returned heavy PDB were 253 (five), 248 (rescue), 247 (spread), 538
(fifteen). Median paired fifteen/five time ratio 2.12. This private
single-thread harness pays common full-grid scoring, all list calculations
and a second seed parse. Other jobs ran concurrently; small differences
between five-start timings are inconclusive. No downstream preparation
or PDBFixer comparison is included here.

### Separate PDBFixer comparison

[`scripts.shortlist_cost`](../../scripts/shortlist_cost.py) ran the same
six masks in sequential, separate macOS processes, one warmup and two
measured rounds per method. [All 39 records](shortlist-cost-2026-12-22.csv)
matched archived output hashes and statuses. Times include each heavy
workflow's checks and serialization. PDBFixer uses seeded CPU retries,
no gap filling, L-chirality and output checks. Neither arm includes full
`prepare`. Peak RSS is for the whole worker, including imports and warmup.

| Method | Median ms | Peak MiB | Total seconds for 12 runs |
|---|---:|---:|---:|
| five | 204.4 | 165.9 | 2.32 |
| fifteen | 392.0 | 162.4 | 4.68 |
| PDBFixer | 129.1 | 97.2 | 8.96 |

PDBFixer had lower median latency and peak memory. Its two 1KEX runs
exhausted retries (3.88 and 3.87 s), dominating the total. Both returned
output. Excluding that mask, the medians were 176.8, 351.1 and 110.3 ms
respectively. The fixed method order, uncontrolled background load and
small sample prevent general throughput claims.

## CPU water experiment

[Original trial](shortlist-water-2026-12-22.csv) ·
[Local geometry](shortlist-water-geometry-2026-12-22.csv) ·
[Protected contacts](shortlist-protected-2026-12-22.csv)

Use the two previous CPU NH1-cis sets after analytical target H: `final`
and `refined_bonus` (the latter corresponds to five). Trigger on a direct
severe clash of a generated ARG heavy atom with H from exactly one water.
Require an unchanged observed O and two newly owned water H, with the
expected graph, lengths and angle. Rotate both H jointly about fixed O
using 256 Fibonacci axes and 5° increments through 180°. After rounding
require all three pair lengths within 0.002 Å and angle within 0.2°,
and >0.10 Å clearance beyond the severe cutoff against external atoms
including crystal images. Reject nearby self copies. Minimize summed
squared movement. Verify idempotence, unchanged observations, bonds,
`.dat` and all other coordinates. Probe excludes waters, so a stable
Probe result alone cannot certify water geometry.

The minimum-movement rule changed only 1BM8 and 1REX. Both inputs
are identical across the two series: two distinct examples. A critic
replayed all 68 rows and independently checked rotations, image
neighborhoods and digests. Both changed waters had unit occupancy.
The second, retrospective rule explicitly requires unit occupancy and
a valid X-ray frame. It also retains existing strong donation to standard
protein backbone O and ASP/GLU/ASN/GLN side-chain carbonyl or carboxylate
O (O–O 2.5–3.4 Å, H–O 1.4–2.5 Å, angle ≥150°, either H).

| CPU selections | Before: quality / hits | Minimum movement | Protected |
|---|---:|---:|---:|
| final | 28 / 5 | 30 / 7 | 29 / 6 |
| refined_bonus | 29 / 8 | 31 / 10 | 30 / 9 |

**1BM8:** 2,465 of 9,216 orientations clear the steric gate but none
retain the strong donor contact to ASP14 OD1. The minimum-movement
solution reduces its angle from 167.8° to 129.6°. With fixed O–O
2.6642 Å and O–H ≥0.9547 Å, the cosine law requires H–O ≤1.795 Å
for an angle ≥150°. Even the unbuffered 1.82 Å cutoff conflicts with
that condition. More rotations cannot solve it. Keep the refusal.

**1REX:** 1,946 orientations clear the gate. No strong outgoing protein
oxygen contact required preservation. The two incoming water contacts
keep their distances to fixed O. Lone-pair alignment and network
energetics were not tested. No claim of a native orientation follows.

### Additional seeds

[CPU stress](shortlist-stress-2026-12-22.csv) ·
[Water follow-up](shortlist-stress-turn-2026-12-22.csv)

Six deliberately selected masks (1BM8, 1REX, 1RCB, 1B8E, 1BGF, 1HEL)
were prepared at seeds 41–43, single-thread CPU. Verify Python random
draws, seed settings, platform, generated heavy coordinates, graph and
metadata. Quality was 14/18 and full hits 11/18. Both water rules changed
only 1REX seed 42, yielding 15/18 quality and 12/18 hits. All three 1BM8
runs already passed. 1B8E retained an expanded Probe conflict and 1RCB
remained over 1 Å. Repeats are not independent proteins.

## Reproduction and limits

Use the retained local input archives from the previous trials. The raw
structures and bulk preparation directories stay local. Run modules from
the repository root with `PYTHONPATH=src:.`, `DVBFIXER_RECONSTRUCTION_ROOT`
set to that root, the scientific environment and pinned Probe 2.18. Use
one thread for OpenMM CPU, OpenBLAS, OMP and VECLIB. Keep existing run
directories immutable; use fresh output directories or a workspace with
only input archives for fixed paths.

* `scripts.shortlist_trial freeze ROOT`, then `choose ROOT FREEZE_SHA`.
  The order of the raw fit array is numeric CCD ID; do not substitute
  the sorted array from `ccd_availability.verified()`. Fifteen is scored
  in three blocks of five before taking the global maximum.
* `scripts.rotamer_frequency lists`, `select LISTS_SHA`, `report FREEZE_SHA`
  use only SHA-checked training deposits. The [prior attempts](shortlist-prior-attempts-2026-12-22.csv)
  and [sealed winners](shortlist-prior-winners-2026-12-22.csv) are linked
  by source and staged digests.
* `scripts.shortlist_live ROOT SELECTION_SHA NEW_DIRECTORY` costs a fresh
  masked search per arm and checks each fit. `scripts.shortlist_report`
  takes `ROOT SELECTION_SHA AUDIT_CSV`. The published tables can also be
  checked without private input archives via `tests/test_shortlist_evidence.py`.
* `scripts.shortlist_all prepare run audit report` uses `tmp/shortlist-01`
  and writes `tmp/shortlist-all-01/report.csv` for that comparison.
* `scripts.water_turn` uses `tmp/water-turn-01`. `scripts.h_seed_stress`
  runs `freeze`, `prepare`, `audit` separately. `scripts.water_guard NEW_DIRECTORY`
  uses the retained CPU and H stress structures. Its local patching of
  the trial functions requires single-process sequential evaluation.
  The first trial is diagnostic only: it relies on prequalified cells
  and does not itself enforce the added unit-occupancy or donor guards.

SHA-256 of archived manifests:

```
shortlist-01/freeze.json          e0e3bc7b87987fd82aca7501e97d45b086a72e83a7ffed99cddf6b35a2343f5f
shortlist-01/selection.json       559b8f62e31f52a2746064b5bff05525850b36327f24c46eebfda41be404c7c1
rotamer-frequency-01/lists-freeze.json  9c90a19d9f79fb0deb5818be77b635578a7e5b80f183022acce0f26e896b28e5
rotamer-frequency-01/freeze.json  57574ddbce5cd1a3eb84d947e6e85039937294a23b4b854942189d254b6f2583
h-seed-stress-01/plan.json        4cd41adc2be9b1080d528e21b61c602c07ae6945e8e6748558ee64b9c4fca4d6
```
