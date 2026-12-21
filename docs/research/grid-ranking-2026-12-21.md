# Ranking long side chains on the expanded grid

Private experiments following `4e015f6`. They require saved research panels.
The [13-case comparison](grid-pilot-2026-12-21.csv) reuses the known
[paired inputs](long-pairs-2026-12-21.csv). All methods see the same expanded
heavy grid, 1,623 eligible proposals out of 5,157. The native structure is
withheld when selecting; the panel itself has been examined before.

## Rules and sources

* **Support** maximizes the sum of `exp(-(d/1 Å)^3)` over eligible poses,
  where `d` is fixed-frame heavy RMSD over the missing atoms with symmetric
  terminal names exchanged when appropriate. Earliest grid index wins ties.
  This is an equal-weight adaptation motivated by the colony energy in
  [Xiang et al.](https://pubmed.ncbi.nlm.nih.gov/12032300/). It measures
  sampling density and depends on the grid.
* **Crystal** first removes poses overlapping observed heavy atoms in neighboring
  crystal images, including water oxygens. Apply the same support rule to the
  survivors. The cutoff is the sum of van der Waals radii minus 0.9 Å.
  Gemmi supplies space-group operations; fractional translation bounds cover
  the search sphere. Only deposited atoms in the masked working input supply
  images; there are no copies of missing atoms. The method assumes a standard
  crystallographic frame and addresses crystal-specific contacts. It is
  inspired by [Xiang et al.](https://pubmed.ncbi.nlm.nih.gov/17206724/) and
  [SCWRL4](https://doi.org/10.1002/prot.22488). No density maps are used.
* **PULCHRA** selects the eligible proposal nearest to the external
  [PULCHRA](https://pmc.ncbi.nlm.nih.gov/articles/PMC2692024/) prediction
  on the damaged chain's N, CA, C, O alone. The local
  [build](https://github.com/euplotes/pulchra) reports 3.06, binary SHA-256
  `7fbc0ca9d9ce006c7a47a035c53fd174c4f3f6c630800c66f07c11c1e652f27c`.
  The external coordinates serve only as a hint. FASPR was not run because
  bundled rotamer data permissions were unclear.
* **Polar** minimizes buried unsatisfied polar atom count minus H-bonded
  generated polar atom count minus salt partners, breaking ties by the prior
  12–6 packing control and grid index. The equal weights and virtual H
  approximation are experimental. See `scripts/probe_polar_dec21.py` and
  the sources for [directionality](https://doi.org/10.1006/jmbi.1994.1334),
  [salt bridges](https://doi.org/10.1002/prot.22927) and
  [buried polar sites](https://doi.org/10.1002/pro.2187).

`scripts/probe_crystal_colony.py PANEL OUT` freezes indices before opening
the parent. External choices use `--extra MAPPING --extra-only` with JSON
`method -> masked SHA-256 -> zero-based grid index`. Each distinct selection
within a run is inserted into the damaged file, with upstream `.dat`, then
processed through shared `prepare` with H and waters. The reread output is
checked against the original mask, including fixed observations, exact heavy
inventory, atom ownership, local geometry, target bonds/stereo, global Cα
chirality and force-field assembly. Saved heavy coordinates must agree with
the staged pose. H placement can vary between invocations. Compare via
`python -m scripts.compare_grid_readback PANEL/verified.csv OUT/verified.csv`.

## Pilot: 1MJC, 1SHF, 1WHI

Medians use all intact pairs, including local geometry failures. Hits require
both a full pass and symmetry RMSD ≤1 Å. All seven arms had 13 intact outputs.

| Arm | Full passes | Hits | Median Å | Closer than legacy |
|---|---:|---:|---:|---:|
| Legacy | 2 | 0 | 2.650 | — |
| Shared | 13 | 1 | 2.500 | 5 |
| Packing | 11 | 0 | 3.010 | 5 |
| Polar | 10 | 0 | 3.514 | 5 |
| PULCHRA hint | 12 | 2 | 2.375 | 7 |
| Support | 13 | 0 | 2.224 | 6 |
| Crystal | 13 | 3 | 1.627 | 9 |

Crystal improved six choices over support and left seven unchanged. The
median paired differences from legacy by parent were +0.069 Å for 1MJC,
+0.274 Å for 1SHF and −1.909 Å for 1WHI. The pooled result hides this
heterogeneity. Run `scripts.compare_grid_readback` with `--by-parent`.
Of two mutual crystal/legacy passes, one was closer. PULCHRA lost 1WHI GLU5
on a local contact. Raw work: `tmp/{crystal,polar,packer}-dec21-01/`,
`tmp/{polar,packer}-readback-dec21-01/`. The polar script's original
pre-import-formatting copy is retained with the frozen rule locally.

## Prior 36-mask panel

On [28 X-ray masks](grid-xray-2026-12-21.csv) from 1PHT and 2LYZ, crystal
had median 1.891 Å vs 2.254 support, 2.380 shared and 2.521 legacy. Crystal
was closer than legacy on 18/28 intact pairs but 0/3 mutual full passes.
Crystal passed 25/28 (two hits); shared passed 22/28 (three hits). Two
shared passes were lost on 2LYZ A68 and A114. Support passed 27/28.

1SRL is solution NMR. The initial prototype treated its placeholder 1 Å
cell as real and discarded every pose on eight masks. The script now
excludes this mode for non-X-ray data and unit cells of that size. The
[NMR comparison](grid-nmr-2026-12-21.csv) reports support only, 8/8 passes,
zero hits, median 2.271 Å versus 2.962 shared and 2.371 legacy. Original
artifacts retained under `tmp/crystal-old-0{1,2}/`.

## Reference-free fallback

`scripts/probe_grid_fallback.py PANEL OUT GUARDED` tries the saved crystal
pair, then support, then shared. It freezes the first pair passing
`baseline_readback` before scoring against the parent. [Retrospective results](grid-guard-2026-12-21.csv)
kept all 13 pilot selections. On the earlier 36 masks, it chose crystal
24 times and support ten times. Neither alternative nor shared passed on
1PHT A7 (geometry) or 2LYZ A35 (the stricter state check requires GLU and
all three prepared files contained GLH). The latter is a limitation of this
private admission rule; the standard local audit accepted shared GLH.
The first fallback run therefore gave 34/36 passes and two hits, with
five gains and one lost pass against shared. On 34 intact pairs, it was
closer than legacy 23 times; on five mutual passes, twice. The single
1SRL source was counted once per mask, with no crystal selection.

## New X-ray panel protocol

The [source ledger](grid-parents-2026-12-21.csv) contains RCSB PDB hashes,
whole-parent qualification and exclusions. Of eleven deposits, eight passed
the same protocol as the pilot. Five parents required only background OXT
completion, never a scored target. One internal mask per type (ARG, GLU,
GLN, LYS, MET) was taken in file order on each parent. No repeated PDB IDs
from prior paired panels. A local BLOSUM62 screen (gap open −10, extension
−1) found no chain pair with ≥30% identity over ≥70% of the shorter chain
between new parents or against the six pilot/previous parents. This does
not exclude remote homology. The two selectors
and fallback order were specified before inspecting new-panel errors.
SCALE matrices on the X-ray panels agreed with the standard cell frame
to within 5e-7 per element and had zero offsets. Images use the masked
working parent, including any background OXT.

## New-panel results

The [controls](grid-controls-2026-12-21.csv), [frozen selections](grid-holdout-2026-12-21.csv)
and [guarded selections](grid-guard-holdout-2026-12-21.csv) all have 40
intact outputs. Hits require a full pass and RMSD ≤1 Å. No changed target
protonation labels were observed. Mask selection, eligibility and crystal
filtering do not use the removed coordinates.

| Arm | Full passes | Hits | Median Å | >2 Å | Closer than legacy |
|---|---:|---:|---:|---:|---:|
| Legacy | 5 | 1 | 2.661 | 25 | — |
| Shared | 35 | 3 | 2.404 | 27 | 22 |
| Support | 37 | 8 | 1.730 | 17 | 26 |
| Crystal | 36 | 10 | 1.500 | 12 | 27 |
| Guarded | 40 | 10 | 1.551 | 15 | 26 |

Crystal changed 14 of 40 support choices: ten improvements and four
regressions. Guarded retained 36 crystal outputs, one support and three
shared pairs. Its 26/40 wins against legacy drop to 3/5 on mutual passes
(median paired difference −0.084 Å). Median paired error improved on six
of eight parents against legacy. Against shared, 25 were closer and five
tied; 23/35 closer on mutual passes. This describes the frozen panel only.

| Guarded vs legacy | Closer / 8 | Hits / 8 | Median guarded / legacy Å |
|---|---:|---:|---:|
| ARG | 4 | 0 | 3.380 / 3.345 |
| GLN | 8 | 2 | 1.435 / 2.640 |
| GLU | 5 | 3 | 1.169 / 2.047 |
| LYS | 5 | 2 | 1.524 / 2.663 |
| MET | 4 | 3 | 1.350 / 1.832 |

Preserve 1A32 ARG6 (5.608 vs 1.984 Å), 1LPE ARG25 (5.402 vs 3.282 Å)
and 1A32 MET58 (1.581 vs 0.344 Å) as explicit regression cases.

The [external contact audit](grid-probe-holdout-2026-12-21.csv) reused
the [Probe 2.18 protocol](reconstruction-paired-2026-12-21.md#repeats-and-external-contacts)
with 40 masks × three arms × two radii. Nuclear severe pairs on restored
heavy atoms and their H summed to 53 guarded (22 direct + 31 attached),
103 shared, 157 legacy. Counts over whole structures excluding water were
914, 988 and 1,068. Guarded had fewer local overlaps than legacy on 20
masks, equal on 12 and more on eight. **21/40 guarded outputs still had
local overlaps** by this different criterion. Two cysteine H outside the
target masks exceeded the ownership cutoff. Electron local counts were
73, 132 and 183. All observed heavy positions were unchanged. These are
repeated-structure totals, not independent samples or normalized clashscores.

Artifacts: `tmp/holdout-dec21-new/panel/`, `tmp/crystal-holdout-01/`,
`tmp/guard-holdout-01/`, `tmp/probe-grid-holdout-01/`. The private strategy
uses several preparations and saved files per case. It has not been
qualified for other mask depths, arbitrary crystals, or general replacement.
