# R1 fixed-distal admission compatibility amendment v1

Date: 2026-11-30. Baseline **0070e68**; persistent
`feature/chemical-reconstruction`; version 0.10.2. This is a prospective,
metadata-only compatibility decision after the retained
[aborted attempt](chemical-reconstruction-cycle-cohort-attempt-01.json), not a
retroactive success or permission for another numerical cohort.

## Reason and immutable boundary

The [R1 protocol](chemical-reconstruction-cycle-solver-v1.md) and its
[30-cell ledger](chemical-reconstruction-cycle-solver-cohort-v1.json) stay
byte-identical to **26dd7ed**. The existing R0 PRO port helper requires generated
CD; nine declared subsets retain CD. Calling that helper for those cells aborts,
not chemical-rejects. The first attempt remains one measured cell, one aborted
cell and 28 unexecuted cells. Preserve original evidence and hashes; do not resume
or adopt that root. Any later repeat must be explicitly labelled.

## Separate observed-distal metadata route

1. Keep `planar_port_constraints`' generated-CD admission and exact outputs/error
   unchanged. Do not add a permissive flag to it or manufacture generated ownership
   to call it. Generated-CD masks continue through the unchanged R0 source adapter.
2. A distinct fixed-distal helper accepts ONLY a source-bound v2 incoming-type
   declaration with observed, fixed incoming C, N, CA AND CD, authoritative C/N/C/C
   elements, angstrom units and occupancy one. No mobile/temporary/generated port
   atoms; no fallback to a caller-declared v1 type. Existing exact directed names,
   component/state/parameter identity, neutral tertiary N graph, real covalent
   incoming C–N link and v2 donor-source/type proof remain mandatory.
3. Reuse the same chemistry/declaration validation and scalar-term owner. Return
   exactly the same five ordered constraints and labels: incoming C–N distance,
   incoming C–N–CD, incoming C–N–CA and CD–N–CA angles, then N/C/CA/CD plane.
   Keep pinned rows, numerical bounds, units and declaration digest semantics.
4. For fixed-CD masks ALL five port terms are fixed-only. They remain in the
   effective source request/planning/measurement, even if unsatisfied. Do not drop,
   soften or repair a fixed conflict; it may legitimately refuse admission.
   This amendment does not imply any of the nine cells will pass planning/geometry.
5. Bind the original prepared request and observations without changing mask,
   observed coordinates/occupancy/identity, links, state or source bytes. The new
   adapter obtains the same incoming source/type/parameter proof using existing
   owners, then records an explicit fixed-distal mode. No withheld/native coordinates
   are used to create or select a pose; no initializer, optimizer, PDBFixer, projector,
   H placement or reference scoring is called by this metadata route.
6. Route only PRO masks without CD to this distinct helper. Do not catch arbitrary
   ValueErrors and relabel them chemical refusal. All other parent adapters and
   the 30-cell denominator/selection rules remain unchanged.

## Tests and further execution gate

Before claiming compatibility, test all seven literal PRO masks on all three
tracked systems with coordinate constructors/optimizer/reference scoring disabled.
Assert masks, exact observation/source/ownership proofs, all five terms and
generated-versus-fixed role, legacy output identity for generated-CD subsets,
old fixed-CD rejection and strict refusal of wrong ownership/proof/element/unit/
occupancy/type/link/identity. Test fixed conflicts remain explicit with no pose
construction. These are metadata/admission tests, not numerical scientific trials.

New preflight records must explicitly bind this amendment hash as well as the
unchanged protocol/ledger and changed implementation/tests/runtime. Old snapshots
are stale for changed code; never rewrite them or present new readback as the old
runner. Preserve old initializer/solver/comparator/projector/H evidence separately.

This work authorizes implementation/testing only. No new cohort, retry or resume
is executed as part of it. A future scientific run requires a fresh prospective
preflight/test snapshot, explicit execution authorization, a new exclusive root
and unchanged numerical policy. No source/mask/state/threshold tuning after viewing
results, no general qualification, H-parent/public/default/dependency/production/
data-license approval, release or main merge is implied.
