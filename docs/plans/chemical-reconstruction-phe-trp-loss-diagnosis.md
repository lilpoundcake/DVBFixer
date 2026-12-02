# Why two aromatic transfer selections worsened

Read-only analysis of [transfer-01](chemical-reconstruction-phe-trp-transfer-results.md).
All four saved pools at both sites were reopened. Raw-coordinate scores,
candidate inventories, rankings and selected rounded RMSDs reproduced the
frozen decisions. The following closest-accepted comparisons use the withheld
reference only to diagnose selection, never to change it. No solver or pose
initializer was invoked; no alignment or aromatic atom-name permutation.

| Target | Old selected final (Å) | Geometric selected final (Å) | Closest accepted geometric start → final (Å) | Final rank of closest label |
|---|---:|---:|---:|---:|
| 1R69 A/PHE44 | 0.294 | 1.845 | 0.471 → 0.471 | 3/16 |
| 1CSP A/TRP8 | 2.854 | 5.202 | 1.342 → 1.342 | 5/16 |

**PHE44: ranking loss and a remaining sampling gap.** The selected and closest
geometric finals both had χ1 ≈ +60°, but opposite χ2 (≈ +90° versus −90°;
reference −102.8°). This is a near half-turn of a phenyl ring, important to
the exact-name endpoint although the ring sides are chemically equivalent.
The frozen scores differed by only 0.000108 (2.336428 vs 2.336536). Better
ranking could recover ~1.37 Å of RMSD but no accepted geometric pose matched
the old 0.294 Å. The old winner's score was 2.280970, lower than either new
pose: retaining it in a combined pool would preserve it under the frozen rule.

**TRP8: the orientation was available before optimization.** The closest accepted
geometric pose already beat the old selection. Its χ1/χ2 were +60°/−90°
(reference +71.1°/−105.8°). The selected fused ring had +180°/−90°. The torsion
penalty was essentially zero for both χ1 modes, and the overlap score strongly
favored the farther pose (1.884 vs 5.424). All 16 attempted geometric finals
passed; another 32 labels were intrinsic refusals with no pose. Adding more
starts or retaining the old pool alone does not resolve this observed preference.

The two cases motivate different tests: preserve complementary old poses and
measure phenyl naming sensitivity as a **secondary** endpoint; for TRP, compare
a source-only discriminator of χ1 modes against overlap alone on new sites.
No tuned score or replacement of the original endpoint follows from these
post hoc minima.

Reproduce with `python -m scripts.chemical_reconstruction_phe_trp_loss_diagnosis NEW.json`.
Per-label raw torsions, ranking components, audit status and rounded RMSDs:
`tmp/chemical-reconstruction-cycle-solver-v1/phe-trp-transfer-loss-01.json`,
SHA-256 `e014b5d76ee98e7551d8b0cc7213904910fa1e89691cc12de3bdab9eadc580e8`.
