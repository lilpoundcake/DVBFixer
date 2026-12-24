# Free diffusion gap reconstruction: licence and native-output audit

Date: 2026-11-30. **Stages 1–2 completed by readback of existing data, not new
sampling. No Rosetta or MODELLER was imported or executed.**

## Objective and boundaries

Restore known-sequence gaps with plausible peptide geometry while minimizing
changes to the observed scaffold. The replacement route must not require an
academic/noncommercial licence, Rosetta packing/minimization, or global scaffold
relaxation. This requirement applies to this experimental replacement route;
it does not silently remove the project's existing legacy backend.

Choose one main engineering candidate, retain native geometry failures, and do
not label heavy reconstruction of a bad proposal as good native diffusion.

For the practical gap-filling task, assess the final model separately: are
the gap and both junctions geometrically plausible in the full assembly, are
observations and retained links preserved, and did reconstruction introduce
problematic contacts? Compare final findings with the source by atom identity.
Report how far generated atoms moved during minimization to distinguish the
diffusion proposal from the refined result. That movement alone does not
disqualify the final model. Different seeds need not agree on an unobserved
loop. The earlier small-correction pilot retains its original scoring rules.

## Licence screen

Code, weights and optional workflow tools are separate. Exact downloaded licence
texts/cards and the Zenodo response are retained under
`tmp/free-diffusion-gap-audit-2026-11-30/license-attempt01/`, with URLs and SHA256
in `sources.json`. No model weights were downloaded in this audit.

| Route / pinned source | Code | Weights | Decision for this route |
|---|---|---|---|
| RFD3, `fnachon/foundry` `7a9c246fbf140a743d14a35248f5039e7723a23a` | BSD-3-Clause | Same licence explicitly covers referenced weights | **Primary engineering candidate**, not qualified replacement |
| Protpardelle-1c cc94, `ee378400f25b801fa481028000f9060183d7fb4c` | MIT | Zenodo record 16817230: CC-BY-4.0 | Permitted with attribution; retained alternative, not a new sampling branch |
| Protenix **v1**, `85767b811c40ed46e73a9b39519cf6bfca8701ba` | Apache-2.0 | Pinned README explicitly includes model parameters | Model terms permit use; full-tetramer Mac resource failures and dependency review keep it secondary |
| Boltz-2 Mac fork, `1431d573c3a02a2cb6b5c3b775e7128c7a98d539` | MIT | Pinned model card: MIT | Permitted; native scaffold drift and full-tetramer resource failure prevent prioritization here |
| FrameDiPT, `74cf94cb7b4ed31d3a0d4230c5739d92cc061c50` | CC-BY-NC-SA-4.0 | Pinned model card has the same NC restriction | **Excluded**, not unrestricted commercial use |
| IDPForge, `e8da98924e956fd307a6df903432e5a271637076` | Educational/research/not-for-profit permission | A permissive dataset label does not override source terms | **Excluded** |

Protenix v2's restricted weights are explicitly excluded, regardless of the
repository's general Apache statement. Protpardelle code MIT must not be
reported as MIT coverage for its separately CC-BY weights. Preserve attribution,
notices, and applicable copyleft obligations when redistributing dependencies.

Required-package metadata from the existing RFD3/Boltz/Protenix inference prefixes
contains 129/92/96 distributions, respectively; none contains MODELLER, Rosetta
or PyRosetta. RFD3 and Protpardelle direct dependency declarations do not require
these engines. Upstream optional sequence-design, structure-evaluation and
postprocessing workflows are **not** automatically admitted by this screen.
This is an engineering licence screen, not certification of every transitive
binary or redistribution of an assembled environment. In particular,
Protenix's `pdbeccdutils` metadata has mixed licence classifiers and needs review
before deployment; BSD SciPy and LGPL MDAnalysis mentioning the GPL's
"occasionally and noncommercially" source-offer clause is not a general ban on
commercial execution.

Primary sources:

- [RFD3 licence covering code and weights](https://github.com/fnachon/foundry/blob/7a9c246fbf140a743d14a35248f5039e7723a23a/LICENSE.md)
- [Protpardelle code licence](https://github.com/ProteinDesignLab/protpardelle-1c/blob/ee378400f25b801fa481028000f9060183d7fb4c/LICENSE)
  and [weight record](https://zenodo.org/records/16817230)
- [Protenix pinned README, including v1/v2 distinction](https://github.com/bytedance/Protenix/blob/85767b811c40ed46e73a9b39519cf6bfca8701ba/README.md)
- [Boltz fork licence](https://github.com/Novel-Therapeutics/boltz-community/blob/1431d573c3a02a2cb6b5c3b775e7128c7a98d539/LICENSE)
  and [weight card](https://huggingface.co/boltz-community/boltz-2/blob/6fdef46d763fee7fbb83ca5501ccceff43b85607/README.md)

## Native output versus our integration

`scripts/audit_free_gap_native.py` independently re-reads nine retained RFD3
outputs: the six explicitly MPS-seeded 1UBQ development runs and three 1NON
full-tetramer runs. The original nominal six-seed cohort with failed MPS seed
transport is not mixed into these counts. No held-out reference coordinates are
read. Neither inference nor refinement runs in this audit.

The 1NON audit starts with unrounded `final_X_L`, the native example's chemical
`gt_atom_name` axis, original graph, final-consumer masks and the pre-forward
mask capture. Model representation names `V0/V1/...` are not mistaken for
chemical atom names. Sequence, case-sensitive chain/residue identity, insertion
codes, all 712 peptide edges, 5,036 represented fixed atoms and 556 generated
atoms are checked. Four terminal OXT are explicitly source-only, not claimed as
native predictions. A single rigid fit uses observed atoms only.

Native, aligned and source-restored stages remain separate. The shared gate is
unchanged. A separate catastrophic-short-bond alarm (<0.9 A) uses the captured
chemical graph, not distance-inferred bonds. Export fidelity is an auxiliary
0.002 A bound, **not** a relaxed geometry-acceptance threshold.

| Retained case | Native/shared geometry | Source restoration | Additional native graph result |
|---|---|---|---|
| 1UBQ A1–72, gap A10–13, six explicit seeds | 4/6 pass; seeds 7/101 each have one severe contact | Same verdicts; no failed junctions | Full-precision chemical graph was not captured for this small cohort; do not report zero short bonds as a measurement |
| 1NON seed 101 | rejected; four physical junction failures | Same rejection | 13 bonds <0.9 A; shortest 0.005097 A |
| 1NON seed 102 | rejected; two physical junction failures | Same rejection | 15 bonds <0.9 A; shortest 0.005038 A |
| 1NON seed 103 | rejected; two physical junction failures | Same rejection | Four bonds <0.9 A; shortest 0.012233 A |

All catastrophic short bonds in these three 1NON outputs involve sidechains,
not two backbone atoms. That does **not** qualify the backbone: junctions and
other full-assembly findings still fail. The native exporter preserves the same
collapsed chemical pairs; bond-length differences are at most 0.00128 A.
Restoring source coordinates does not introduce the failures. Represented
observed atoms are preserved after the whole-assembly fit to maximum 4.91e-6 A.

The shared gate does not expose all these catastrophic bonds as bond-length
categories (notably seed 103). These candidates are rejected for other findings,
but the missing category must not be read as chemically sound sidechains.
Pre-refinement graph-based screening is required in the next prototype; this
audit does not modify production validators or thresholds.

This excludes **post-output mapping, PDB rounding and source copying** as the
origin of the measured collapse. It does not prove all conditioning features or
the full sampler correct. The prior native reference-feature receipt confirms
zero protein reference positions/false masks are the pinned transform's intended
policy, not an accidentally omitted ASP conformer. A prior CPU/native versus tiled
MPS *last-call* control also reproduces collapse given shared conditioning, but
does not establish whole-trajectory equivalence.

## Existing free correction path: retrospective readback only

The two rejected 1UBQ outputs already had independently retained **OpenMM
Reference, generated-only** derivatives: 1,000-iteration cap, zero restarts,
no preconditioning and no observed motion. Re-reading them gives:

| Seed | Geometry after historical OpenMM correction | Generated backbone RMS/max change | Observed coordinate change |
|---|---|---|---|
| 7 | pass | 0.2194 / 0.5295 A | 0 |
| 101 | pass | 0.2163 / 0.5403 A | 0 |

Generated-heavy RMS/max changes are 0.3148/0.7786 A and 0.2948/0.7528 A.
The four already-clean raw proposals were not rebuilt. Thus this **one small
case** has four native passes plus two passing free-tool derivatives, without
Rosetta or movement of observations. This is not a new six-seed experiment,
not proof of a prospectively bounded correction policy, and not resolution of
1NON or of general long/multiple-gap reconstruction.
The cropped 1UBQ source's pre-existing missing terminal OXT remains a separate
readiness issue; a shared geometry pass is not blanket MD/preparation readiness.

## Decision and next gate

RFD3 is the single main engineering candidate because code/weight terms allow
the intended use, the recorded consumer preserves the scaffold, and some native
short-gap proposals are already geometrically usable. It is **not** yet a
qualified MODELLER replacement or a general solution for the user's 1NON case.
Do not silently replace that hard target with only the positive 1UBQ control.

The next correction prototype should reuse the free generated-only OpenMM route,
with prospective movement/time limits, all clean raw outputs left untouched and
catastrophic chemical-graph failures refused before minimization. Only if a
source-bound local motion control is necessary should it use a predeclared mask
and original-coordinate anchors; the rest of the scaffold stays fixed. No
global relaxation, Rosetta rescue, ad hoc per-failure constraints, new engine
or model-weight sweep is justified by this audit. A successful small correction
must precede a new predeclared multi-case cohort; difficult cases remain visible.

Evidence: `tmp/free-diffusion-gap-audit-2026-11-30/native-attempt03/`, including
the frozen input/code plan, executed-code snapshots, native bond measurements,
separate aligned/source-restored files and gate reports, and historical OpenMM
movement readback. `native-attempt01/02` are earlier **read-only audits**, not
sampling attempts or additional scientific seeds. No production defaults or
public capability changed. Focused verification: 29 tests passed, Ruff passed.

## Stage 3: prospective bounded free correction pilot

The user authorized the next stage. A new private protocol was frozen **before**
the two new structural minimizations; it did not rerun any model. Evidence is in
`tmp/free-diffusion-gap-correction-2026-11-30/attempt01/`.

The same nine source-restored raw proposals were admitted independently using
source-record custody, global L, the common full geometry gate and a canonical
PDB-template chemical-graph screen. Generated-touching heavy bonds outside
0.9–2.2 A are catastrophic admissions, not candidates for this small correction.
The resulting early-refusal counts for 1NON are 14/17/4 (short **or long** bonds),
distinct from the earlier unrounded-native short-only counts 13/15/4.

`free_gap_correction_policy.py`, `free_gap_openmm_worker.py` and
`run_free_gap_correction.py` declare one uniform protocol:

- All observed heavy atoms massless/fixed; source PDB records byte-identical.
- Generated atoms only, with positional references at the **raw proposal**, not
  at an intermediate result: backbone k=10,000 and sidechain k=1,000 kJ/mol/nm².
- Per generated residue: backbone RMS ≤0.25 A, any backbone atom ≤0.50 A,
  CA ≤0.30 A, any generated heavy atom ≤1.0 A. Both native and serialized
  coordinates must pass; no complex averaging, alignment, clipping or re-anchoring.
- Existing OpenMM boundary refiner, Reference platform, one structural call capped
  at 1,000 iterations, inherited tolerance 10 kJ/mol/nm, seed 7, zero restarts,
  no geometry preconditioning or selected-junction restraint. Standard chirality,
  trans-amide and peptide-angle protection is common to every eligible proposal.
- 180-second child timeout, one CPU thread, pressure-v2/RSS-8-GiB watchdog, no
  solvent, inference, sequence design, Rosetta or licensed MODELLER import.

Only two proposals entered correction. The four clean raw proposals were copied
unchanged, and all three 1NON proposals were refused before minimization.

| Proposal | New per-residue backbone RMS maximum | New backbone atom maximum | New CA maximum | New heavy maximum | Observed native/output motion | Final geometry |
|---|---:|---:|---:|---:|---:|---|
| 1UBQ seed 7 | 0.103761 A | 0.147547 A | 0.094148 A | 0.764661 A | 0 / 0 | pass |
| 1UBQ seed 101 | 0.096373 A | 0.130378 A | 0.104343 A | 0.767851 A | 0 / 0 | pass |

Both serialized results also pass the prospective limits, have zero full CLI
geometry errors/warnings, global L, no cis non-PRO, and empty request issues and
admission failures. This remains a cropped source with one **pre-existing missing
terminal OXT** readiness finding. The temporary force-field system adds A72:OXT
and disposable hydrogens; these are not exported or called diffusion-generated.
The optional boundary-refinement result fields now expose measured fixed-heavy
movement and temporary added heavy identities. They add evidence without changing
the existing default refinement objective or publishing source completions.

Workers completed in 2.084/2.056 seconds including preparation, with sampled peak
RSS 97,796,096/100,925,440 bytes. These are correction-only subprocess measurements,
not inference times or guaranteed upper bounds on unsampled transient memory.
Energy now includes the declared raw-reference positional restraints and must
not be directly ranked against the historical unrestrained repair energies.
Actual iteration counts and mathematical stationarity are not established.

Independent readback re-ran admission and geometry on all nine artifacts, checked
unchanged clean candidates, absence of workers/candidates for refusals, exact
source records, returned native coordinates, native/serialized displacement and
final scientific status, without another minimization. The first readback stopped
on an in-memory tuple versus JSON-list comparison even though serialized results
were identical; the failed audit is retained. JSON-canonical comparison fixed the
evidence check without rounding numbers or relaxing bounds. Authoritative proof:
`independent-readback-v2.json` and its archived auditor.

This demonstrates a bounded **free** correction path for one development gap,
not general reconstruction qualification and not repair of 1NON. No observed
atom release or fallback was required; production defaults remain unchanged.

### Next cohort: declared inputs, not executed samples

`tmp/free-diffusion-gap-correction-2026-11-30/cohort-input-declaration.json` binds
three tracked source fixtures and fixed holdout selectors:

| Source | Explicit holdout | Full observed protein context |
|---|---|---|
| `regressions/1FR2.pdb` | A45–48 (4 residues) | A and B |
| `protein_context/1TIM.pdb` | A101–108 (8 residues) | A and B |
| `protein_context/1A3N.pdb` | A65–72 (8 residues) | A, B, C and D |

Source SHA256s match the tracked fixture manifest. Selected windows are present,
canonical-heavy complete and have no alternate/partial records; whole-source
chemical/sequence/context admission is **still pending**. Seeds 17/29 and an
upper budget of six serial RFD3 calls are declared. Each has a 600-second,
8-GiB RSS/MPS-driver pressure-v2 limit (maximum model time one hour). No silent
cropping, generic fallback, replacement of failed inputs, new engine or weight
sweep is allowed. No model call has executed for this panel.

Before execution, materialize requests with shared affine SEQRES placement,
explicit protein-only projection and inventory of excluded heterogens. For this
internal-gap cohort, report unobserved terminal reference overhangs under the
explicit no-terminal scope; preserve every existing internal reference gap.
Withheld coordinates are evaluation-only and must not reach conditioning,
fitting, selection or correction. Unsupported source chemistry, missing observed
heavy atoms or ambiguity must remain admission refusals, not silently repaired
inputs. Keep old 1UBQ as development controls and old 1NON failures visible; do
not resample the hard case to seek a lucky pass. Training disjointness is not
established. The panel is not execution-ready merely because its windows exist.

Focused verification for stage 3: 47 tests passed and Ruff passed; no full-suite
or prospective multi-case acceptance claim.

## Stage 4: declared panel admission and interrupted first sample

Evidence: `tmp/free-diffusion-gap-cohort-2026-11-30/attempt01/report.json`.
`prepare_free_gap_cohort.py` binds the declared source checksums, preserves retained
records and separates withheld coordinates from conditioning. Source geometry is
checked after OpenMM atom deletion from the full topology, not by inventing a
peptide bond across the holdout. No observed-coordinate repairs were made.

- **1FR2 admitted:** A45–48, both full observed chains, 1,657 fixed and 32 generated
  heavy atoms. Shared affine SEQRES placement with `no_terminal=True` yields
  A3–85 and B2–132 (83/131 residues), from SEQRES lengths 86/134. There are no
  other internal reference gaps. Native conditioning contains zero generated
  coordinates and fixed sequence; withheld-coordinate perturbation leaves the
  conditioning source unchanged. The cc94 profile identifier in the request is
  used solely for shared mask/schema construction, not cc94 execution or public
  RFD3 capability.
- **1TIM refused before sampling:** 31 severe retained-scaffold clash findings.
- **1A3N refused before sampling:** explicit protein/nonprotein LINK requires a
  chemistry decision. Neither source was repaired, cropped, substituted or sampled.

RFD3 checkpoint SHA256 matched the declaration and engine HEAD remained
`7a9c246fbf140a743d14a35248f5039e7723a23a`. The existing source-component-width
patch is retained and captured, not an unreported clean-source claim. A separate
trace entry permits only seeds 17/29 and checks chemical identities, all physical
peptide edges, fixed coordinate/sequence masks and effective sampler settings.

**Seed 17 is a technical failure, not a scientific result.** It reached the actual
MPS float32 sampler, 200 configured timesteps/two recycles; the last available
device snapshot records 35 completed diffusion-module forwards and a sampled
driver peak of 5,435,523,072 bytes. The existing guard's conservative 6-GiB driver
ceiling was declared explicitly (below the panel's 8-GiB maximum). No pairwise
memory patch specific to the old 5,592-atom 1NON case was reused.

The outer command timed out after its configured 1,400,000 ms limit; the guard
did not publish final telemetry, and its child survived with parent PID 1. The
owned child was explicitly terminated and exit confirmed. Recovery observed
7,029 seconds of wall-clock age; the cause and any host-suspension/clock effect
are **not established**. The nominal 600-second child limit therefore cannot be
claimed as enforced. No final native endpoint, completed sample, geometry pass,
held-out accuracy score or OpenMM correction exists. First-noisy, native input
and effective-model evidence remain retained.

Independent input readback verified all 1,689 native identities, sequence and
ownership, matching actual consumer masks and an observed-only rigid-fit maximum
of 3.644e-6 A. This verifies input transport only, not a correct sampler trajectory
or endpoint. **Seed 29 was not started.** Restore and verify the watchdog and
parent/child cleanup before further model calls; do not automatically retry seed
17, increase budgets or reinterpret partial execution as acceptance. The launcher
now stops a normally returned failed/missing guard report rather than continuing
the cohort, but that change alone does not close the watchdog failure gate.

Historical 1UBQ development successes and 1NON catastrophic negatives remain
unchanged. No production capability or `main` change was made.

### Explicitly authorized seed17 retry, 2026-12-01

The user requested another run. Attempt01 remains unchanged. A separate
`free_gap_watchdog.py` starts before Torch import and independently bounds the
owned session-leading child using both wall and monotonic clocks, including guard
disappearance. Non-ML timeout and guard-loss controls passed. The original guard
continues enforcing RSS/MPS/pressure; no scientific settings or budgets changed.

`attempt02/1FR2/seed-17` completed in 113.408 seconds, with 199 measured denoiser
calls (200 configured timesteps, two recycles), sampled RSS peak 3,253,157,888 bytes
and driver peak 5,446,008,832 bytes. Native identity, sequence, masks and complete
peptide graph passed independent readback. Native fixed observations match after
one observed-only rigid fit to 3.644e-6 A. The final source-restored candidate
preserves observed atom records byte-for-byte, passes global L and geometry with
no severe findings, and needs **no OpenMM correction**. One clash warning and two
inherited missing-terminal-OXT readiness findings remain visible.

Held-out coordinates were read only after generation and acceptance. In the
original frame, exact-name RMSD is 0.142 A for backbone, 0.177 A for CA and
0.714 A for all 32 generated heavy atoms (no symmetry matching). The exporter
resets physical chains to ordinal 1; explicit request-axis mapping verifies all
atom identities and native/export fidelity to a maximum 0.001027 A after an
observed-only fit. The initial unmapped export check is retained separately.

Authoritative report:
`tmp/free-diffusion-gap-cohort-2026-11-30/attempt02/report-v2.json`.
Candidate: `attempt02/1FR2/seed-17/candidate.pdb`. Seed29 was not started; this
single completed retry does not establish broader qualification or change the
1TIM/1A3N refusals or the old 1NON negative controls.

### Declared seed29 continuation, 2026-12-01

The user authorized the second declared seed. Same conditioning/checkpoint,
600-second child cap, conservative 6-GiB MPS ceiling, 8-GiB RSS ceiling and the
independently tested watchdog were retained. No additional seeds or automatic
retry were launched. Seed29 completed in 107.665 seconds, 199 denoiser calls,
sampled RSS peak 2,908,340,224 bytes, driver peak recorded in `device-final.json`.
Swap growth was 1,825,505,280 bytes: retained telemetry, not by itself a
pressure-v2 stop criterion or evidence of a geometry failure.

Both completed seeds were independently re-audited with
`scripts/audit_free_gap_cohort.py`. The seed17 readback exactly reproduces its
previous candidate digest. Native identities, peptide graph, actual consumer
masks, unrounded bonds, observed-only fitting, source-restored geometry and
ordinal-mapped exporter fidelity pass for both. First-noisy hashes differ; the
second seed is not an accidental copy of the first sample.

| Seed | Raw geometry | New OpenMM corrections | Heldout backbone RMSD | Heldout CA RMSD | Heldout heavy RMSD |
|---|---|---:|---:|---:|---:|
| 17 | pass | 0 | 0.141891 A | 0.177255 A | 0.713943 A |
| 29 | pass | 0 | 0.167748 A | 0.181594 A | 0.803622 A |

Scoring uses exact chemical names in the original frame, without fit or symmetry
optimization; references are read only after generation and admission. Across
the two samples, generated-backbone RMS difference is 0.130723 A and all-heavy
RMS difference is 0.332549 A. Both preserve source records byte-for-byte, with one
clash warning and two missing-terminal-OXT readiness findings each. Neither
claim is “warning-free” or blanket MD readiness.

The two-seed full-context **1FR2 A45–48** check is complete. It is still one short
gap, not a multi-structure success or general MODELLER replacement qualification.
1TIM/1A3N refusals and 1NON negatives are unchanged. Authoritative combined record:
`tmp/free-diffusion-gap-cohort-2026-11-30/attempt02/two-seed-comparison.json`.
Seed29 candidate:
`attempt02/1FR2/seed-29/audit/candidate.pdb`. Further cases require a separately
declared evaluation; no silent substitution, source repair or backend search.

### Real-gap shortlist after user clarification, 2026-12-01

The 1FR2 control restored artificially withheld A45–48, not a natural internal
gap. Following the user's request, source-only curation now explicitly separates
actual missing coordinates from heldout controls. No model was run.

Evidence: `tmp/real-internal-gap-shortlist-2026-12-01/attempt01/SHORTLIST.md`
and `shortlist-v2.json`. Unmodified RCSB 1KTZ and 1BRS downloads retain URLs,
checksums, SEQRES and REMARK 465/350. Shared affine placement uses original
identities and observed continuity; no artificial deletions or altloc selection.

- **1KTZ A55–72**, `DTTHSTVLGLYNTLNPEA`: actual 18-residue internal absence.
  Assembly 1 has two copies (four protein chains, 376 observed residues).
  ASU-only protein inspection has complete canonical observations and no checked
  severe findings; full-assembly geometry/transport/resource admission remains
  pending. This is a historical research case, not an independent new holdout.
- **1BRS D64–65/E64–65**, `EN`: actual two-residue absences. They belong to
  separate biological dimers A/D and B/E, not one biological hexamer. Both
  gapped dimers contain incomplete observed sidechains; D14 also has alternate
  coordinates. They remain blocked without an explicit preparation decision.
- **Supplied 5J13 derivative:** actual SEQRES gaps are inventoried, but incomplete
  observations and differing supplied FASTA/SEQRES require construct review.
  The 13-residue A114→A133 gap must not be mislabeled as all 18 numerical slots.

No claim of 2–3 execution-ready inputs: 1KTZ is the first proposed candidate,
the other two are explicit blocked reserves. No old refusal, negative control,
public capability or production default changed.
