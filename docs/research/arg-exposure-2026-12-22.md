# ARG exposure and retention of initial poses

## Protocol before new-panel evaluation

Keep the [previous 18 and ten masks](arg-selection-2026-12-22.md) for
retrospective diagnostics only. Screen the new deposit list against the
training chains, those two panels, the intervening two transfer cases and
previously admitted new chains. Use the existing sequence screen, record
all exclusions and parent failures, and take only the first eligible
observed internal after-CB ARG per admitted parent. No replacement.
Strip REMARK 500 before preparation. Keep waters, crystal checks, exact
identities and all previous geometric tolerances.

Compare legacy and shared-heavy on the same masks with corrected radial
and a single exposure-adjusted score. For each scoring rule, report the
raw top pose and five-start selection using the same refinement and
penalty as before. Also evaluate preserving the **winning start** before
its refinement if no explicit contact in the previous local objective
has overlap ≥0.40 Å. Use the same graph exclusions, radii, analytical
side H and observed asymmetric unit as the optimizer. This proxy lacks
other generated H and differs from Probe. Require a positive crystal
margin on the start. Never replace a failed five-start selection; keep
all failed steps. Share preparation of identical staged poses.

Freeze choices before parent evaluation. Primary comparison: exposure
five-start vs radial five-start, after analytical H. Secondary: retention
vs the corresponding refined choice and availability on the corrected
grid. Report original H separately. Count all admitted masks including
failures, broad admission, target H geometry and expanded nuclear Probe
quality, and quality with symmetry-aware RMSD ≤1 Å. Show exact-name
results and individual losses. Compare paired RMSD on mutual broad passes.
No threshold changes or rule selection based on new-panel outcomes.

## Result and decision

Keep the existing public behavior. The correction made the shortlists
more promising on reused masks, but often favored overly crowded poses.
On the new panel both five-start methods produced one full hit, 2CKX
A599. The exposure rule improved its RMSD from 0.796 to 0.583 Å and
lost the 1GVP output. Neither preservation rule gained a hit.

### New deposits

The [ledger](exposure-parents-2026-12-22.csv) lists 20 preselected
RCSB X-ray deposits in order (selection SHA-256
`8b8f234d4094d9e25ad8c981349132e99b9212927617ad2ec7f7e82a97a5d4a8`).
The metadata search favored single-chain proteins of 80–165 residues,
resolution better than 2.2 Å, no unmodeled residues or nonpolymer
entities. Screening used all 58 earlier comparison entries plus **all**
preceding readable deposits, even excluded ones. It flagged three,
including 1S29 against excluded 2E8C. Another three had nonwater
heterogens. Six failed intact admission: four altloc refusals, one OXT
clash and a 2PII particle mismatch (2715 current vs 2714 legacy/shared).
This heuristic does not exclude remote homology.

Eight parents qualified. An independent reviewer checked the selection
hash, 497 manifest entries, sequences, first eligible sites, deletions
and all 88 target heavy records against the original deposits. Two
declared masks could not enter the grid:

* 2H2C A28: both controls wrote outputs, but SCALE differed from the
  cell transform by up to 3.226 × 10⁻⁶ (limit 10⁻⁶). No image-qualified
  result was counted.
* 1QMR A17: shared-heavy refused a severe clash. [Legacy](exposure-extra-2026-12-22.csv)
  published at 2.248 Å and failed geometry. This is a pipeline loss.

Consequently the six-grid comparison is conditional on successful
shared-heavy preparation and frame validation. Counting all eight
declared masks, radial five published 6/8 and centered five 5/8; each
had **1/8** full hits. Keep both losses in end-to-end reporting.

### Conditional results on six evaluable masks

The [corrected pools](exposure-coverage-2026-12-22.csv) contained 155
poses and ten hits distributed over three sites. Both top-five lists
included hits for two sites. After [selection](exposure-choices-2026-12-22.csv),
four radial and six centered [steps](exposure-attempts-2026-12-22.csv)
failed image checks, including all five centered steps at 1GVP.
There were 22 distinct staged inputs. [Readback](exposure-new-2026-12-22.csv)
verified observations and heavy edges for all 46 published rows,
including controls (34 distinct PDBs). Arrows show original → analytical
H. Quality = broad checks, site H and zero severe expanded local Probe
pairs. Hits add six-heavy symmetry RMSD ≤1 Å, without superposition.
Medians use published poses only, including geometry failures.

| Method | Published | Median Å | ≤1 Å | Broad | Quality | Hits |
|---|---:|---:|---:|---:|---:|---:|
| Legacy | 6 | 3.269 | 0 | 0 → 0 | 0 → 0 | 0 → 0 |
| Shared-heavy | 6 | 2.516 | 0 | 1 → 1 | 0 → 0 | 0 → 0 |
| Radial top | 6 | 1.351 | 0 | 4 → 4 | 0 → 0 | 0 → 0 |
| Centered top | 6 | 1.162 | 1 | 3 → 3 | 0 → 0 | 0 → 0 |
| Radial five | 6 | 1.092 | 3 | 6 → 6 | 1 → 2 | 0 → 1 |
| Centered five | 5 | 0.899 | 3 | 5 → 5 | 1 → 1 | 1 → 1 |

On five mutual broad passes centering improved two (2CKX −0.214 Å,
1DSL −0.464 Å), tied two and lost 1BGF (+0.381 Å). Mean gain was
0.059 Å. Excluding radial's 4.073 Å 1GVP from the paired comparison
matters. There was one mutual broad pass vs shared-heavy (1KEX,
1.972 → 1.331 Å) and none vs legacy. Non-inferiority remains untested
on a meaningful intersection.

[Contact attribution](exposure-pairs-2026-12-22.csv) explains several
misses. Both methods reached 0.899 Å at 2DYI but retained four pairs,
three internal to ARG. At 1DSL centered five reached 0.823 Å even by
exact names but had two pairs. The radial 1BGF pose reached 0.815 Å
with one pair and HE 0.226 Å out of plane (limit 0.20 Å). No exact-name
hit passed quality. Preserving starts changed radial 2CKX to 0.896 Å
and 1GVP to 4.118 Å; both got worse. No centered winner was retained
before refinement. All quality and hit counts were unchanged.

## Historical controls and interpretation

`exposure_rank` subtracts the mean null weight for each target atom
class per contact below 5 Å. The null combines training neighbor counts
at 5–7 Å with spherical shell volumes. The outer counts reproduced the
original log weights. No coefficient was fitted. Both five-start arms
subtract four times the final local objective from the starting score.

* [Historical ranking](exposure-ranking-2026-12-22.csv): on the 18
  development and ten transfer masks, top-five coverage rose from 5 to
  7 and 3 to 6 sites respectively. On transfer the median within-case
  Spearman correlation with contact count reversed from −0.591 to
  +0.746. At 1WBA the sole hit moved from rank 169 to 4, yet the final
  winner was pose 262 at 3.828 Å after refinement.
* [Transfer replay](exposure-history-2026-12-22.csv): vs [radial five](arg-five-transfer-2026-12-22.csv),
  centered five lost 1OPA and 2I1B, falling from 4/10 to 2/10 full hits
  and from 1/5 to 0/5 unflagged hits. Quality fell from 9/10 to 8/10.
  Retention changed only 1HEL, worsening RMSD 1.638 → 1.761 Å.
* [Surface audit](exposure-sasa-2026-12-22.csv): median side-chain
  solvent-accessible area vs parent was +3.30/+14.83 Å² for radial
  and −19.49/−10.87 Å² for centered tops (development/transfer).
  After adjustment for the ranks of neighbor counts within 4 Å, radial
  score vs area rank residual correlations were only +0.03/+0.15.
  The grid itself is biased. [New top poses](exposure-surface-new-2026-12-22.csv)
  showed smaller shifts (+1.53 vs −5.46 Å²). Shrake–Rupley used 8192
  points per atom, 1.4 Å probe, CB plus the six rebuilt atoms and fixed
  protein heavy atoms without water. Crystal sensitivity adds only fixed
  protein mates; it is separate from the mandatory full image veto.
* [Radial retention](exposure-preserve-2026-12-22.csv) kept nine
  development starts and three historical transfer starts. [Readback](exposure-retained-2026-12-22.csv)
  showed no change in quality totals, but lost 1IGM and 2I1B. The
  [separate reviewer comparison](exposure-step-review-2026-12-22.csv)
  of single starts vs guarded steps also found that retaining every
  quality pass would block three gains. Its reference-selected rows
  are diagnostic only.

## Reproduction

Use the previous checkout-only artifacts, automatic OpenMM platform
and Probe 2.18.211005. `python -m scripts.exposure_rank freeze DIR`
then `score DIR` reproduces the ranking comparison. Run
`exposure_preserve DIR CSV` before `exposure_history freeze DIR2`
and `exposure_history replay DIR2` for cache reuse. Use fresh paths
and preserve the historical cache locations in `exposure_history`.
New-panel commands from the repository root, with `PYTHONPATH=$PWD/src:$PWD`:

```sh
python -m scripts.exposure_panel freeze "$PANEL" "$GRID" "$RUN"
python -m scripts.exposure_panel replay "$RUN" "$PROBE" "$CSV"
python -m scripts.exposure_audit "$RUN" "$CSV"
python -m scripts.exposure_surface "$RUN" "$SURFACE_CSV"
```

`tmp/exposure-new-01` holds original sources, `panel`, `grid`, the full
eight-case `declared.json`, selection and parent evidence. `tmp/exposure-run-01`
holds frozen choices, logs and readback. The other evidence roots under
`tmp/` are `exposure-extra-01`, `exposure-rank-01`, `exposure-preserve-01`,
`exposure-history-01`, `exposure-critic-01`, `exposure-critic-step01`
and `exposure-critic-admission-01`. These local PDBs are not distributed
with the CSVs.
