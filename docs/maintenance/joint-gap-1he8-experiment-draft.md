# Experiment draft: joint reconstruction of two 1HE8 gaps

**Retrospective draft written 2026-11-26; not an admitted research-log record.**
Follows the four sections of the upstream experiment template at
[`research-log` revision 49bcf9598549302b6f334c25010aaaa6bd55ab57](https://github.com/norsage/research-log/blob/49bcf9598549302b6f334c25010aaaa6bd55ab57/templates/en/experiment.md).
No hypothesis, prospective criterion, formal record ID or run commit was invented.
The execution commit and earliest execution date are not established from the
inspected receipts; the archive snapshot date is **not** a substitute. This draft
therefore has no schema-conforming `run:` frontmatter and must not be presented
as passing upstream `check.py`. A project-wide board has not been initialized.

## What was done

Private pilot `joint-gap-pilot-1HE8-v1`, seed 7: jointly generate 1HE8 chain-A
residues **436–456 and 489–497** with cc94 in one MPS call, 500 ODE updates,
scale 1, churn 0 and no fallback. Conditioning was the union of original observed
source contexts, not predictions for the other eight gaps. The old full prediction
served only as the output graft frame. The joint proposal was independently
materialized and subjected to generated-only OpenMM CPU refinement, with 250
maximum iterations and four restarts; anchors and other records were fixed.

Historical preflight reports macOS arm64, Python 3.12, Torch 2.6.0, OpenMM 8.5.2
CPU refinement and engine revision `ee378400f25b801fa481028000f9060183d7fb4c`.
Checkpoint SHA-256:
`a58c009ead22b6f79ef61d44e258b432b0fada1dfd8d44cb7a137d7459038a15`.
These are historical runtime facts, not a claim that the runtime is restored.

## What came out

All evidence paths below are relative to the restored study directory; use the
[restore procedure](research-log-pilot.md#restore-and-inspect) rather than live
`tmp/`. Full file digests are in the restore receipt ([external evidence](README.md#external-evidence): `research-log-pilot-restore-2026-11-26.json`).

| Measurement | On what (n) | Value | Evidence |
|---|---|---|---|
| Shared sampling calls / ODE updates | One seed, two jointly generated gaps | 1 / 500 | `seed-7/trace.json`: `sample_invocations`, `ode_updates` |
| Tokens / generated atoms | Same invocation | 155 / 201 | `seed-7/trace.json`: `tokens`, `generated_atoms` |
| Pair geometry after refinement | One retained final candidate | **Failed** | `final-verification.json`: `pair_geometry_passed` |
| Remaining pair-local findings | Same candidate | One bond-angle finding, five clashes | `final-verification.json`: `remaining_pair_findings` |
| A437 N–CA–C angle | Same candidate | **141.1°**, reported expected interval 95–125° | Bond-angle finding in that array |
| Global all-L check | Same final structure | Passed | `final-verification.json`: `global_all_l` |
| Outside-group record preservation | Same materialization/refinement | Passed | `final-verification.json`: `independent_outside_group_record_check_passed`; `seed-7-materialized/summary.json`: `other_records_unchanged` |
| Whole-complex geometry / topology qualification | Same control | Failed / not qualified | `final-verification.json`: `whole_complex_geometry_passed`, `topological_qualification` |

No cross-seed spread is available: **n = 1**, not four independent neural samples.
The four refinement restarts are not four sampling replicates. The five clashes
involve A437 and A457–459; complete atom pairs and overlaps remain in the JSON.
These measurements were read from restored historical reports, not recomputed
with today's scientific stack.

## Deviations

Sampling completed, but the resulting geometry was rejected after refinement.
Raw and refined full structures, native arrays, refinement search diagnostics,
and negative findings remain preserved. Bounded-anchor relaxation was not run;
earlier independent-gap outcomes were not replaced. Historical logs retain
warnings about unavailable ESMFold/MPNN weights and Foldseek; successful sampling
does not imply those optional tools were installed.

Two archived source snapshots match their declared hashes (`adapter-source.py`
and `transport-source.py`), but those hashes do **not** match the corresponding
files in archive commit `fd48788fc60a2d4cdfb328c73545d21137cbfc6c`.
Inspection of 23 all-ref commits changing the three declared code paths did not
find the exact adapter/transport revisions. This does not prove that they never
existed in Git; it leaves the execution commit and dirty-state provenance unknown.
The archived snapshots, not an invented clean-tree claim, are the retained
evidence. The shared checkpoint reader hash matches the archive commit's file;
that partial match does not establish the whole run's code identity.

## What follows from it

For this seed and input, a joint cc94 call completed but generated-only refinement
did not produce an accepted pair geometry. All-L output alone was insufficient.
Neither superiority nor inferiority to independent gap generation is established.
Loop interpenetration was not topologically qualified. No public profile or
broader scientific qualification follows from this result.

The independent archive restoration makes this negative outcome readable without
the original `tmp/` folder. It does **not** make the study self-contained for a new
sampling run: checkpoints, runtime, exact execution provenance and licensing
remain separate gates. See the [custody and deletion limits](research-log-pilot.md#custody-and-deletion-gates).
