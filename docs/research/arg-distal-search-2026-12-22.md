# ARG: allocating ten starts and widening distal torsions

Keep the ten-start control. The [earlier χ audit](arg-contact-geometry-2026-12-22.md)
found a large drop in coverage at χ3. Favoring distinct initial χ1–3
triples actually lost four masks with a close pose. Allowing larger
continuous changes to χ3 and χ4 recovered one close pose, which lost
in ranking.

## Fixed-budget comparisons

Reuse the historical 18/10/6 masks. Start with the same 81 ideal CCD
placements, order initial crystal-clear starts by steric objective then
numeric index, require at least 15 clear, and spend ten attempts even
when refinement fails. Keep the existing refined_bonus score and first
maximum. Freeze lists before evaluating fits and winners before joining
outcomes. Compare direct six-heavy RMSD ≤1 Å, allowing NH1/NH2 exchange.
Full requires broad admission, target H geometry and zero expanded local
severe nuclear Probe pairs in addition to that distance test.

| Selection | Passing attempts / 340 | Close available / chosen | Full available / chosen | Median symmetric Å |
|---|---:|---:|---:|---:|
| First ten | 263 | 17 / 13 | 15 / 12 | 1.217 |
| Distinct χ1–3 | 230 | 13 / 10 | 12 / 9 | 1.402 |
| Distinct within first 15 | 245 | 17 / 13 | 15 / 12 | 1.197 |
| Branch at χ3 | 254 | 17 / 13 | 15 / 12 | 1.197 |
| Branch at χ4 | 262 | 17 / 13 | 15 / 12 | 1.268 |

The [prefix experiment](arg-prefix-plan-2026-12-22.json) ran 1,020 live
attempts. Take the first start per distinct triple until ten, fill any
remaining places by steric order, then restore original order. The
secondary arm limits the scan to 15. All [attempts](arg-prefix-attempts-2026-12-22.csv)
matched archived stage digests, issues and scores; a critic reconstructed
the lists and choices independently. Distinct triples summed over masks
rose from 232 to 340 (bounded: 299). Of 108 displaced starts, 91 passed;
only 58 replacements passed. Median initial objective rose from 12.79 for
displaced starts to 67.23 for replacements. Coverage through χ3 at 40°
rose 24→25, while coverage through χ4 fell 19→12. Favoring new triples
also drops alternative terminal orientations and changes steric quality.
The [per-mask results](arg-prefix-results-2026-12-22.csv) include these
torsion diagnostics and the original archive gaps.

The [paired experiment](arg-branch-protocol-2026-12-22.csv) replayed
archived fits. Retain the first five. For each in turn append the first
unused clear start sharing χ1–2 but changing χ3 (χ4 free), or, separately,
sharing χ1–3 but changing χ4. Skip missing alternatives and fill vacancies
in original order at the end. There were 149 and 114 alternatives per
170 anchors; 261 and 277 of 340 starts overlapped control. A critic
reproduced all 1,020 slots and 102 choices. The [original summary](arg-branch-summary-2026-12-22.csv)
reports archive coverage before supplemental preparation. Branching at
χ3 and bounded diversity both gained 1A8Q and lost 1ALB. Branching at χ4
changed only 1RCB, without crossing the threshold. No arm selected an
exact-name hit.

### Supplemental preparation after the heavy results

The [combined summary](arg-pool-summary-2026-12-22.csv) and
[mask-level table](arg-pool-results-2026-12-22.csv) cover every passing
start in all five lists. Join by masked source, index and staged digest.
Reuse the [366 historical readbacks](shortlist-all-2026-12-22.csv);
run shared prepare with water retained, analytical ARG H replacement and
Probe 2.18 for all missing stages, without reselection. There were
[22 new prefix poses](arg-pool-prefix-2026-12-22.csv) and
[31 more branch poses](arg-pool-branch-2026-12-22.csv). All 53 produced
PDBs and passed observed atom and bond checks. 48 passed broad, 18 passed
quality and one passed full: 1A32 #70 at 0.985 Å. Both branch lists
already contained a full hit there. We did not repeat the older H runs.

All 34 winners per strategy passed broad. Distinct triples passed quality
30 times versus 31 for each other strategy. They gained 1A8Q but lost
1TIG, 1LKI, 1HEL and 1ALB on full hits. Omitting both related groups
left 7/25 versus 9/25 for each other strategy. The empirical changes
are paired and exploratory.

## Continuous range, heavy atoms only

[Protocol](arg-distal-protocol-2026-12-22.csv) · [Fits](arg-distal-heavy-2026-12-22.csv) ·
[Outcomes](arg-distal-results-2026-12-22.csv) · [Paired changes](arg-distal-pairs-2026-12-22.csv)

Hold the first ten fixed and widen only the χ3 and χ4 optimizer limits
from ±25° to ±40°. Keep the original objective, H bounds and validation.
An initial run bound the wrong objective and was isolated before scoring.
The corrected control reproduced all archived traces. A separate live
implementation agreed on starting and staged digests, passes and winners
for all 680 attempts and confirmed unchanged observed atom records.

94 of 340 attempts exceeded the old range (60 at χ3, 56 at χ4, 22 at
both). Only 64 of 268 passing poses and one winner exceeded it. Severe
clash alone dropped 32→25, image-only failures increased 38→40 and seven
failed both checks in each arm. Symmetric coverage rose 17→18 (1BFG);
exact coverage rose 2→3 (1RHB). Selected symmetric and exact hits remained
13 and zero. The best passing 1BFG pose improved from 1.016 to 0.778 Å;
the chosen pose stayed at 1.902 Å. New wider-range outputs have no
downstream qualification.

## Interpretation and replay

[Hintze et al.](https://doi.org/10.1002/prot.25039) describe joint
side-chain torsion distributions for validation. [Harder et al.](https://doi.org/10.1186/1471-2105-11-306)
model continuous torsions, and [Shapovalov & Dunbrack](https://doi.org/10.1016/j.str.2011.03.019)
describe backbone-dependent rotamer frequencies and angles. These results
motivate examining joint coverage; they do not prescribe this grid or
the ±40° bound. Following the distinction between representation, search
and scoring in [Francis-Lyon & Koehl](https://doi.org/10.1002/prot.24555),
report both availability and selection. Repeated masks, related structures
and historical tuning preclude generalization. No licensed tables, density
maps or sealed deposits were used.

Use the [single-thread setup](ten-cost-2026-12-22.md#reproduction) and
retained historical inputs. Run `python -m scripts.arg_prefix freeze ROOT`,
then `live ROOT SHA` and `report ROOT SHA` with the preceding printed digest.
For `scripts.arg_branch` use `lists`, `decide SHA`, `report SHA`; for
`scripts.arg_distal_bounds` use `freeze`, `report SHA`. Use fresh output
locations. The branch replay needs its linked protocol in the output
folder. `scripts.arg_pool_audit ROOT TABLE SHA` prepares uncovered poses;
`scripts.arg_pool_report` joins the tracked readbacks in a fresh output
tree. Replay tests compare against existing CSVs without rewriting them.
