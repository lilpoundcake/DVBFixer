# Saved aromatic placement diagnosis, 2026-12-02

The [frozen eight-case result](chemical-reconstruction-aromatic-comparison-results.md)
remains 5/8. This follow-up checks retained records. No PDB trial or optimization
was repeated; the held-out coordinates are used only for retrospective scoring.

## What poses were available?

Exact-name, fixed-frame RMSD (Å) after PDB rounding. “Closest” uses withheld
coordinates after selection; it measures what was available, not an achievable
selection rule.

| Target | Accepted poses | Selected | Closest accepted | Previous in-house method |
|---|---:|---:|---:|---:|
| 1TIM A/PHE6 | 4 | 5.615 | 1.497 | 4.059 |
| 1TIM A/TRP12 | 8 | 6.326 | 0.939 | 2.486 |
| 1CRN A/PHE13 | 3 | 4.703 | 2.768 | 4.519 |
| 2CI2 I/PHE69 | 5 | 5.021 | 2.002 | 1.057 |
| 2CI2 I/TYR61 | 1 | 3.394 | 3.394 | 5.685 |
| 2CI2 I/TRP24 (separate readback) | 5 | 4.739 | 4.524 | 3.050 |

On three of the five originally scored sites, a pose better than the prior
method was present but discarded. On 1TIM TRP12 the eight accepted objective
values span only 0.7396389975–0.7396390129 despite the large RMSD spread. On
2CI2 PHE69, better ranking could help but could not recover the prior method's
accuracy. On 2CI2 TRP24 none of the five retained poses came close to it.

## Two TYR nonselections

Each had 16 solver returns, all unsuccessful. The counts below refer to the
raw returned coordinates, with each start counted once per finding.

| Finding | 1TIM A/TYR47 | 1CRN A/TYR29 |
|---|---:|---:|
| SLSQP: linesearch / incompatible inequalities / iteration limit | 11 / 5 / 0 | 8 / 7 / 1 |
| Reported iterations (range) | 5–45 | 7–600 |
| Cα–Cβ length outside interval | 15 | 14 |
| Cβ–Cγ length outside interval | 15 | 13 |
| Cβ–Cγ–CD1 angle outside interval | 16 | 12 |
| Cβ/CD1/CD2/Cγ plane failed | 16 | 13 |
| CE1/CE2/CZ/OH plane failed | 14 | 13 |
| CZ–OH length outside interval | 13 | 13 |
| Severe overlap with an eligible atom | 12 | 6 |
| Global L check failed | 7 | 8 |

Nine 1TIM and three 1CRN starts had identical last two saved parameter vectors.
Even the least-violating return at each site had a negative normalized hard row
(−8.07 and −5.42, respectively). These are not merely failures of the final
rounding check. Violations cluster on **both** substituents, and 31/32 starts
stopped for a reason other than the iteration limit. Terminal records identify
the failing constraints, not a proof of chemical infeasibility or a unique
cause of the SLSQP failures.

## Readback and implications

The objective now uses the writer's original `fsum(float(r)**2 …)` in both
writer and reader. Equality is exact; a one-ULP perturbation is rejected. For
2CI2 TRP24 the run never published a placement manifest. The follow-up hashes
the retained files and tests a **separate, in-memory** manifest against source
and intrinsic authority, all branch decisions and the original selection rule.
This can validate the current bytes, not retroactively authenticate an original
completion manifest. No files are added to the original run.
The separately verified selection was intrinsic label 3, placement 1, with
rounded RMSD 4.739 Å. The in-memory manifest digest was
`d1932770b56ccb5a33d0493d6ea3539acf66d201b8fbc98bad1914845e807b16`.

Prioritize a **ranking-only** experiment on fixed, already generated poses:
compare a source-only sidechain torsion/context score against the frozen
least-squares ranking, then validate on other residues. For TYR, separately
test starts that place CB and OH in the correct local ring geometry and preserve
the observed Cα stereochemistry, with all acceptance checks unchanged. Neither
experiment is evidence for changing the default method.

Reproduction: `python -m scripts.chemical_reconstruction_aromatic_diagnosis --output NEW.json`.
Per-pose raw/rounded RMSDs and per-start TYR audit details and terminal
checkpoint displacements are retained in
`tmp/chemical-reconstruction-cycle-solver-v1/aromatic-comparison-01-readonly-diagnosis.json`.
SHA-256: `4600adccd4d09166d19422ef038e691cee59665c0e28d7b0a2c3c1e492f52035`.
