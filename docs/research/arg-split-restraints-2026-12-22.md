# ARG: separate proximal and distal restraints

The most promising follow-up is to keep the original ten-start decision
and repeat just its winning start with softer χ1–2. It retained every
control full hit, gained three and limited the largest symmetric RMSD
regression to 0.102 Å. This variant was devised after inspecting the
split results. Keep it experimental and retain the original control.

## Design and first comparisons

Use the [previous 34 masked sources](arg-torsion-priors-2026-12-22.md)
and the same ten starts per mask. In the solver only, subtract
`1.125 × Σ xᵢ²` and `2.25 × xᵢ` from the objective and corresponding
gradient components, with displacements in radians. The primary comparison
softens χ3–4 (distal); the secondary softens χ1–2 (proximal). Keep the
original ±25° limits, rounded final objective, gates and ranking. Freeze
all attempts and decisions before parent evaluation. The joint arm is
the earlier four-angle soft experiment.

[Plan](arg-split-fit-plan-2026-12-22.json) · [Attempts](arg-split-fit-choices-2026-12-22.csv) ·
[Heavy results](arg-split-fit-results-2026-12-22.csv) · [Refusals and pairs](arg-split-fit-summary-2026-12-22.json)

| Arm | Passing / 340 | Close available / selected | Exact available / selected | Changed winner indices |
|---|---:|---:|---:|---:|
| Control | 263 | 17 / 13 | 2 / 0 | 0 |
| Distal | 263 | 18 / 13 | 2 / 0 | 2 |
| Proximal | 259 | 20 / 15 | 3 / 0 | 4 |
| Joint | 259 | 19 / 14 | 3 / 0 | 5 |

Close means direct RMSD ≤1 Å on the six generated heavy atoms, allowing
NH1/NH2 exchange. Exact uses original names. An independent reviewer
reran all 1,360 slots: start and output digests, issues and decisions
matched. The proximal series includes a solver failure at 1RCB #26.
Distal gained 1IGM but lost 2CKX on selected proximity. Proximal gained
coverage on 1IGM, 1WBA and 2I1B. The latter was only 0.006 Å above the
threshold in control. The original 1WBA winner stayed outside the cutoff.

## Additional run with the winning index fixed

[Protocol](arg-split-replay-plan-2026-12-22.json) · [Choices](arg-split-replay-choices-2026-12-22.csv) ·
[Extra readbacks](arg-split-replay-readbacks-2026-12-22.csv)

All four proximal index switches were on masks that missed in both arms.
Three caused sizable regressions (1A19 +2.245 Å, 1MOL +1.041 Å,
1LVE +0.548 Å). To separate ranking from coordinate refinement, take
the original winner's **initial** coordinates and run a single proximal
fit on that start. Do not rank again. Record any rejection and retain
the admitted original in that event. All 34 live extra fits passed,
matched the corresponding proximal stage digests and agreed with an
independent selection replay. This costs 374 optimizations instead of 340.

Relative to control, 24 winners were closer, nine further and one
unchanged. Mean symmetric RMSD dropped 1.930→1.902 Å; median paired
change was −0.015 Å. The largest regression was 1BM8. At 0.90/1.00/1.01 Å
the heavy hit counts were 14/15/15 vs 13/13/14. On the 25 masks outside
the two previously flagged groups, the heavy advantage at 1 Å was one
hit and disappeared at the other two thresholds.

### Marginal runtime

Two fresh single-thread processes ran the control followed by the extra
fit for each in-memory input. Each excluded one warm-up, checked both
output digests and kept the same within-case order. In
[forward order](arg-split-cost-forward-2026-12-22.csv) median control /
extra / total was 220.2 / 72.6 / 296.4 ms. In
[reverse order](arg-split-cost-reverse-2026-12-22.csv) it was
208.6 / 71.0 / 277.4 ms. Medians are computed separately. Total elapsed
time increased by 35.5% and 37.0%. The standalone extra fit repeats setup,
including grid construction. Reusing the existing search state is a future
optimization. Timings exclude downstream preparation and Probe.

## Hydrogen and contact checks

[Audit plan](arg-split-audit-plan-2026-12-22.json) · [New readbacks](arg-split-readbacks-2026-12-22.csv) ·
[Winners](arg-split-results-2026-12-22.csv) · [Paired panels](arg-split-summary-2026-12-22.csv)

Reuse outcomes only on identical source, grid index and staged digest.
Of 68 split selections, seven reused prior evidence and 61 required
fresh shared preparation with water retained. The fixed-index follow-up
required four more preparations. All arms published 34 structures and
passed broad admission, including checks of observations and heavy edges.
Quality additionally requires target H geometry and zero expanded local
severe nuclear Probe pairs after analytical replacement of 11 ARG H.
Full adds the symmetric RMSD cutoff. All exact-name full counts were zero.

| Arm | Quality | Full | Development / transfer / six | Excluding related | Median sym / exact Å |
|---|---:|---:|---:|---:|---:|
| Control | 31 | 12 | 3 / 4 / 5 | 9/25 | 1.217 / 1.526 |
| Distal | 29 | 10 | 4 / 4 / 2 | 6/25 | 1.292 / 1.574 |
| Proximal | 32 | 15 | 5 / 5 / 5 | 11/25 | 1.207 / 1.544 |
| Joint | 32 | 14 | 5 / 5 / 4 | 10/25 | 1.471 / 1.684 |
| Fixed index | 32 | 15 | 5 / 5 / 5 | 11/25 | 1.207 / 1.512 |

Proximal and fixed gained 1B8E (0.768→0.708 Å, local clash cleared),
1IGM (1.057→0.814 Å) and 2I1B (1.006→0.915 Å). Three gains and zero
losses give two-sided exact McNemar p=0.25 before accounting for repeated
exploration or relatedness. The panel sizes are 18, 10 and six. No new
full hit was gained on the six-mask panel.

For a post hoc contact check, transplant only the six generated heavy
and eleven generated side-chain H coordinates into the prepared control
environment. Repeat Probe 2.18 without water or crystal copies. All 34
[fixed](arg-split-cross-fixed-2026-12-22.csv) and all 34
[proximal](arg-split-cross-proximal-2026-12-22.csv) local severe counts
matched their original counts. For [distal](arg-split-cross-distal-2026-12-22.csv),
the 1DSL clash persisted but 2DYI lost its clash in control surroundings.
That failure is environment-sensitive. These 102 tests are contact
diagnostics only; they do not replace the original readbacks.

## Private backbone-dependent start experiment

Separately, use installed PyRosetta for local research only. For each
selected grid index, substitute a backbone-dependent mean only when a
unique sample maps to its four nearest circular centers. Use observed
φ/ψ, retain original start order, apply the initial crystal gate again
including self and spend rejected slots. This tests shifting the already
selected starts. It does not evaluate ranking a regenerated full grid.

339 of 340 mapped uniquely. 1RFB position 10 stayed unchanged. All
340 start digests and initial gates matched independent reconstruction.
35 starts across 14 masks failed the new crystal check; 305 reached
optimization and 252 passed. Close availability rose 17→20 and selected
hits 13→14 (+1IGM, 2I1B; −1BGF). Exact availability rose 2→3 with
zero exact winners. Median symmetric/exact RMSD worsened to 1.372/1.583 Å.
No H readback was run for these outputs. Licensed data and integration
code remain private. Neither qualification nor redistribution is authorized.

## Reproduction

Use the [single-thread setup](ten-cost-2026-12-22.md#reproduction) and
the retained historical masks. Run `python -m scripts.arg_split_fit ROOT`
then repeat with the printed seal appended. For downstream preparation
run `python -m scripts.arg_split_readback ROOT/choices.csv SHA AUDIT distal proximal`
with the file digest from the audit plan. Run `scripts.arg_split_replay`
with a fresh directory, then repeat with its seal. The report module
reads the dated archives; `tests/test_arg_split_readback.py` verifies
their replay without writing over them. `scripts.arg_split_contacts`
takes a new output directory, audit directory, replay directory and arm;
`scripts.arg_split_cost` takes a fresh CSV path and forward or reverse.
The reserve panel was not used. All results are retrospective.
