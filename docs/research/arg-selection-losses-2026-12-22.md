# Where the ten-start ARG search loses accurate poses

Keep the current ten-start control for further research. On the same 34
historical masks, choosing the most central pose among the top three
lost nine full hits. More starts improved coverage but failed to improve
selection beyond fifteen. No public backend changes or new deposits.

## Loss audit

[Per-mask findings](arg-loss-masks-2026-12-22.csv) ·
[Panel counts](arg-loss-summary-2026-12-22.csv)

Use the [shortlist protocol](shortlist-2026-12-22.md) and each prefix
of the same fifteen starts, including failed attempts. A close pose passes
the heavy checks and has direct RMSD ≤1 Å over the six deleted ARG atoms,
allowing NH1/NH2 exchange. Full hits additionally require broad admission,
target H geometry and zero expanded local severe nuclear Probe contacts
after analytical H placement. Each mask belongs to exactly one column.
All 102 winner indices and staged digests matched prior controls.

| Starts | No close pose | Close but no full hit | Full available but outranked | Full selected |
|---:|---:|---:|---:|---:|
| 5 | 19 | 2 | 3 | 10 |
| 10 | 17 | 2 | 3 | 12 |
| 15 | 15 | 2 | 4 | 13 |

At ten starts the selector retained 12 of 15 attainable full hits. On
1B8E and 1RHB the close poses each had one expanded Probe contact. All
gains from increasing the budget came from development (1 → 3 → 4 of
18). Transfer remained at 4/10 and the later panel at 5/6.

## Primary comparison: choose a medoid

[Plan](arg-medoid-plan-2026-12-22.json) ·
[Scores and distance sums](arg-medoid-choices-2026-12-22.csv) ·
[Selections](arg-medoid-results-2026-12-22.csv) ·
[Summary](arg-medoid-summary-2026-12-22.csv)

Rerun `ten_combined` on masked bytes. All 340 attempts matched archived
traces, with 263 passing and 77 rejected. Sort passing poses by decreasing
`refined_bonus`, retaining start order for ties. Within the first three
(secondary: five), choose the actual pose minimizing the sum of unsquared
pairwise symmetric RMSDs. Use PDB-rounded coordinates without fitting,
centering or averaging, with the original score rank breaking ties.
One mask had just one pose and another had four; use the available prefix.
Freeze choices before joining any outcomes by source, index and staged SHA.

| Rule | Changed | Broad | Quality | Full | Median symmetric / exact Å |
|---|---:|---:|---:|---:|---:|
| Highest score | 0 | 34 | 31 | 12 | 1.217 / 1.526 |
| Top-three medoid | 22 | 34 | 28 | 3 | 1.825 / 2.056 |
| Top-five medoid | 23 | 34 | 26 | 3 | 1.827 / 1.946 |

The top three and top five each contained full hits on 13 masks. Uniform
random selection within those sets would yield 4.67 and 2.85 expected
hits respectively. Neither medoid gained a hit. Top-three improved heavy
RMSD on seven and worsened it on 15; top-five improved five and worsened
18. Top-three recovered quality at 1B8E but lost it at 1BM8, 1RHB, 1KEX
and 1DSL. All exact-name hit counts were zero. Excluding both previously
flagged related groups left 9/25, 1/25 and 2/25 full hits respectively.
The critic independently reproduced every selection from the archived
coordinates (maximum distance sum discrepancy 1.07 × 10⁻¹⁴ Å). No
minimum-cost ties occurred. Similarity among correlated proposals was a
poor guide to accuracy on this panel.

## Extending the same score beyond fifteen starts

[Attempts](arg-budget-attempts-2026-12-22.csv) ·
[Choices](arg-budget-choices-2026-12-22.csv) ·
[Freeze](arg-budget-freeze-2026-12-22.csv) ·
[Results](arg-budget-results-2026-12-22.csv) ·
[Summary](arg-budget-summary-2026-12-22.csv)

Reuse the [exhaustive refinements](ccd-ranking-2026-12-22.md), keeping
only initially crystal-clear starts in increasing steric order, ties by
numeric index. Cap each prefix at the number available. Score in groups
of five; pad incomplete groups with distinct earlier entries, ignoring
their repeated results. All first-fifteen records matched (510 including
failures). An independent critic scored without blocks. All 136 decisions,
digests and availability flags agreed; RMSDs differed by less than
5 × 10⁻⁸ Å due to archive rounding.

| Limit | Attempted | Passing | Close available | Close selected | Median symmetric Å |
|---|---:|---:|---:|---:|---:|
| 10 | 340 | 263 | 17 | 13 | 1.217 |
| 15 | 510 | 366 | 19 | 14 | 1.161 |
| 40 | 1,323 | 697 | 23 | 12 | 1.268 |
| All clear | 2,266 | 835 | 23 | 12 | 1.268 |

These are heavy-only results. At 15 starts 1A8Q improved from 4.278 to
0.973 Å. At 40 it instead reached 2.919 Å, and 1TIG regressed from 0.700
to 2.906 Å. All-clear and 40 returned identical winners. At each budget
two masks had an exact-name close candidate and none selected one.

## Post hoc score decomposition

[Plan](arg-terms-plan-2026-12-22.json) ·
[Terms](arg-terms-choices-2026-12-22.csv) ·
[Paired selections](arg-terms-results-2026-12-22.csv)

Drop one term at a time from the final ranking only, without retuning.
All 263 original scores reproduced exactly. The signed differences below
are the winner minus the highest-ranked full hit. The middle term includes
both steric overlap and parameter deviation penalties.

| Mask | Full rank | Winner / full RMSD Å | Radial | −4 × objective | +2 × matches |
|---|---:|---:|---:|---:|---:|
| 1A32 | 6 | 4.978 / 0.886 | +4.756 | +0.268 | 0 |
| 1IHB | 8 | 1.793 / 0.747 | +1.793 | −0.030 | 0 |
| 1GVP | 3 | 4.327 / 0.811 | +1.413 | +0.254 | 0 |

Radial enrichment dominated those gaps. Removing it still failed to
recover any missed hit across the entire candidate set and lost 1BM8.
Omitting the objective lost 1ALB. Omitting donor–oxygen matching lost
1ALB, 1TIG and 1HEL. The independent replay matched all 136 choices,
including the tied 1WBA objective-free scores (start 6 before 10).
All arms passed broad admission on 34 masks. No single deletion helped.

## Scope and reproduction

These are repeatedly examined, related inputs. Downstream H evidence
comes from the existing 366 readbacks; automatic H placement was not
repeated. These tests establish neither transfer performance nor optimal
weights. The 24 reserved structures remain sealed.

Use the [single-thread setup](ten-cost-2026-12-22.md#reproduction).
Run `python -m scripts.arg_loss NEW_ROOT` for the CSV-only audit.
The remaining experiments require retained local masks or fit archives.
Use fresh directories; pass each printed digest into its readback step:

```sh
python -m scripts.arg_medoid MEDOID_ROOT
python -m scripts.arg_medoid_eval MEDOID_ROOT MEDOID_DIGEST
python -m scripts.arg_terms TERMS_ROOT
python -m scripts.arg_terms TERMS_ROOT TERMS_DIGEST
python -m scripts.arg_budget freeze
python -m scripts.arg_budget report BUDGET_DIGEST
```

The budget experiment reserves `tmp/arg-budget-01`. The tracked tests
verify archived selections and readbacks without the private structures.
