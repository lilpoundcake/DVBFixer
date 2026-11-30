# Prospective topology-aware cycle embedding — planning only

Date: 2026-11-30; baseline **13628b9**; persistent
`feature/chemical-reconstruction`; version 0.10.2. User approved this prospective
plan after the read-only [aromatic diagnosis](chemical-reconstruction-aromatic-diagnosis-v1.json).
No constructor, new numerical profile, coordinates, sampling or public capability
is implemented or authorized by this document. The coordinate-free control matrix
is a separate planning artifact, not executed tests or a new native cohort; see the
[control specification](chemical-reconstruction-topology-embedding-controls-v1.json).

## 1. Hypotheses, evidence and non-goals

The [completed R1 cohort](chemical-reconstruction-cycle-cohort-results-v1.json)
retains 15 PRO selections, six fixed-source refusals, eight aromatic rejections and
one absent TRP. Its 15 available PRO pairs are conditional/dependent, not a general
superiority result. PHE/TYR returned inward-CZ rings; TRP returned crossed five-rings.
All 64 aromatic branches had passing fixed terms and numerical success. Their sole
generated/fixed graph boundary was CB–CA: the CA-origin harmonic base was zero, and
the eight perturbations were not chemically embedded ring shapes. Independent
saved original witnesses passed full geometry; twelve PHE branch boxes already
contained such witnesses. TYR/TRP witness-in-box feasibility remains unresolved.

These observations motivate three SEPARATE hypotheses:

- **Topology:** a graph-consistent intrinsic ring embedding could avoid the repeated
  concave/crossed initial shape classes without importing a reference pose.
- **Search:** valid starts may still fold during joint Cartesian refinement; changing
  starts alone does not prove embedding preservation, convergence or geometry.
- **Domain:** start-relative boxes change world-space support when starts change.
  Improved outcomes under different support are not initializer-only causality.

No claim that topology is the unique cause, one proposed method will fix R1, or
planarity implies convexity. No repair of the two observed PRO port conflicts
(0.198/0.237 A against 0.05 A), tolerance relaxation, H integration, public/default/
dependency replacement, version bump, release/main merge or data-license approval.
The immutable R1 protocol/ledger, fixed-distal amendment and all old records stay
unchanged. Old failures must never become passes through a changed reader.

## 2. Reuse and separation of roles

Use existing `CycleConstructionProblem`, complete coverage, source/state authority,
exact atom identities, fixed/generated ownership, observed source frame, connections,
scalar bond/angle/stereo/plane constraints and full retained context. Reuse existing
source adapters, geometry/global-L validators and measurement-only comparator owners.
Keep source byte authentication OUTSIDE construction. No new chemistry tables,
element/variant/residue-name rules, ideal-coordinate overlays, rotamers, learned
poses, PDBFixer outputs or withheld/native coordinates in the constructor.

Proposed private roles (names are design placeholders, not new APIs):

| Role | Inputs/output and approval boundary |
|---|---|
| `CycleTopologyPlan` | Pure graph/authority/boundary proof; no generated coordinates |
| `IntrinsicEmbeddingRecord` | Later intrinsic generated-ring coordinates and full provenance; not a source-frame pose or physical pass |
| `EmbeddingPlacementPlan` | Later fixed/generated attachment/alias/DOF plan; no independent per-span positioning |
| `EmbeddedCycleStarts` | Later finite, prospectively declared source-frame starts; never a qualified Candidate/H parent |
| `EmbeddedSolveTrace` | Later numerical attempts/failures; no implicit native selection |
| `EmbeddingAudit` | Independent graph/shape/source/physical readback; never a coordinate builder |

S0 below implements only the first role after separate approval. Do not create
unused numerical DTOs, a public Strategy/GeometryPlan variant, native cohort or
parser-budget expansion merely to implement graph planning. Keep scientific graph
logic in the existing private reconstruction package and I/O in research adapters.
The broad engine remains extensible to retained complexes and other chemistry;
this bounded experimental planar slice is not a protein-only public policy.

Before any numerical embedding implementation, define a sealed scalar/graph view
from existing coverage/constraints: exact identities, elements/aromatic authority,
scalar metrics and permitted observations, with external authority/proof digests.
Do not expose complete prepared/withheld source or authority ideal Cartesian poses
to that numerical role. Existing scalar-angle derivation may use its canonical
authority owner outside construction; that is not permission to copy an ideal
pose. Future nonleakage controls must distinguish scalar invariance from changed
external provenance when an ideal coordinate frame is rigidly transformed.

## 3. Planar eligibility is chemistry-bound, not a residue-name list

The first proposed embedding family is **authority-declared planar convex bounded
faces**, not arbitrary rings. Eligibility needs a resolved exact chemical graph and
explicit aromatic/planar authority bound to the cyclic atoms/edges. Existing
aromatic flags may identify a proposed aromatic block, but do not by themselves
qualify its metric feasibility or prove every chemical aromatic system has convex
faces. Convex bounded faces are a labelled research construction prior, not a new
experimental observation or silent change to the original request constraints.

- Monocyclic and edge-fused planar blocks are the first numerical design target.
  Face sizes/topology come from the graph, never PHE/TYR/TRP atom-name placement.
- Saturated/puckered PRO and other nonplanar rings must NOT be flattened. Preserve
  their existing path/results; record `nonplanar-embedding-family-not-qualified`
  for this proposed family rather than a chemical infeasibility claim.
- Spiro articulation and bridged systems must be identified and retained as graph
  metadata, with placement/support explicitly unqualified where necessary. Do not
  silently split or force them into independent planar poses.
- Mixed/ambiguous aromaticity, unsupported chemistry, inconsistent explicit planar
  authority, unresolved links or source-fixed conflicts fail closed with reasons.
  Never infer bond orders/planarity from source proximity or a favourable fit.
- Full context, glycans/ligands/opaque neighbours and exact chain/resid/icode/altloc/
  occurrence identities remain source-bound. This does not reopen any R0 envelope
  restriction or qualify chemistry outside its existing admission.

## 4. S0: bounded metadata-only graph and face planner

### 4.1 Complete topology and boundary inventory

From authoritative heavy edges, compute connected components, bridges,
biconnected blocks, articulation atoms and cycle rank `E - V + components`.
Partition cyclic blocks without losing acyclic linker/substituent edges, shared
atoms, external covalent links, constraints or generated islands. Preserve the
full original graph and a complete edge-to-block inventory; never substitute an
arbitrary smallest-cycle basis for the chemical graph.

Record observed/generated membership for every node, directed attachment edges,
which observed atoms actually provide graph boundaries, and immutable source-frame
anchors separately. Three observed frame atoms do NOT mean three independent
bonded boundaries for a ring. A one-boundary block is underconstrained for placement,
not chemically impossible; S0 records its missing placement DOFs without inventing
observed anchors or generating a harmonic/ideal pose. Shared atom identities must
alias a single future coordinate variable across blocks/faces.

### 4.2 Combinatorial plane-embedding proof

For the small admitted planar candidate blocks, enumerate canonical rotation systems
(cyclic incident-edge orders) within explicit metadata budgets. Walk directed darts
to obtain oriented facial walks. Require every dart exactly once, correct reversed
edge incidence, connected genus-zero Euler count and simple bounded-face walks.
Canonicalize cyclic order, global reversal and exact-identity tie breaks; retain
which representation changes are merely equivalent. Check any supplied embedding
from scratch rather than trusting its cached face list.

Do not identify different atom identities via graph automorphisms. Combinatorial
global-reversal deduplication must retain an orientation token: later source-frame
mirrors/stereochemical alternatives are not automatically physically equivalent.

The first planner budgets are: inherited complete target maximum 64 heavy nodes,
128 edges and 16 generated variables; **4,096 rotation-system candidates** per
block and **256 inequivalent plane-embedding/outer-face candidates** per problem.
Count before enumeration where possible. Exhaustion returns a labelled metadata
budget refusal with counts, not truncated alternatives or nonplanarity. A proved
nonplanar graph, unsupported chemistry and a resource limit are distinct outcomes.
No new graph dependency or licensed tables are required for this bounded planner.

Outer-face choice is part of the explicit plan. If authority does not uniquely
identify it, retain all eligible labelled choices within budget and keep ambiguity
visible; numerical start selection is a later frozen decision. **Do not declare
the longest cycle, an SSSR or every chordless cycle to be the face set.** Audit
face incidence and global embedding, including fused shared-edge orientation.

### 4.3 S0 outputs and checks

Bind source/problem/observation/graph/constraint/policy digests, exact node/edge
order, bridge/block/articulation/face/dart inventories, cycle rank, planar-authority
coverage, generated/fixed roles, boundary/frame distinctions, budget counters and
explicit unsupported/ambiguous states. Every numerical/geometry/H/public approval
property remains false. `planned-topology-only` is not `embedding-ready`.

Independent readback recomputes graph incidence and embedding proof with all
coordinate builders, direct numerical solves, PDBFixer and reference access disabled.
Check tampered identity/edge/face/reversal/ownership/boundary/authority/budget caches.
Use canonical digests/JSON, not permissive Python numeric equality. Keep existing
codec byte/node/depth limits and old polymorphic variants; only a necessary private
standalone metadata root may be added. No complete source/native byte payload is
introduced into a numerical object.

## 5. Candidate intrinsic geometry — NOT numerical-ready

After S0 tests and separate numerical specification, build planar blocks from their
graph/face plan and authoritative scalar metrics, not atom names or fitted ideal XYZ.
A concrete candidate is an **oriented facial metric embedding** in its own 2-D
frame: shared vertices have one variable, face edge lengths/angles use existing
authority, and shared fused edges have opposite face incidence. Fix only intrinsic
translation/rotation gauges; these are not new observed atoms.

For a proposed convex bounded face oriented counterclockwise, every nonincident
vertex must lie on the declared interior side of every directed face edge, with a
prospectively specified dimensionally correct area margin. Local turn signs alone
are insufficient (a star polygon can have consistent local turning). Independent
checks also need nonadjacent segment intersection, vertex coincidence, face-interior
overlap/containment, cyclic order and the whole fused edge/vertex incidence proof.
Mirroring the intrinsic drawing is a labelled alternative, not an inferred CIP
assignment; existing chemical stereo and global L remain additional constraints.

**The exterior fused boundary need not be convex.** Convexity belongs only to the
declared bounded faces, not the indole-like exterior or an arbitrary cycle basis.
Likewise a planar embedding is not a metric solution: all bonds, angles, closures,
stereo, substitution/linker geometry and planarity still need independent checks.

Do not assume a regular polygon for every face can be glued into a valid fused
metric structure, or that a Tutte/barycentric drawing preserves chemical lengths/
angles. Such drawings may supply a topological scaffold ONLY if prospectively
chosen, bounded and fully provenance-bound; not silently a physical witness.
The choice of intrinsic constructive seed, exact constraints/residuals/gauges,
solver, margins, tolerances, starts and budgets is explicitly **not frozen here**.
No coordinate call is allowed until that separate numerical profile is complete.

## 6. Source-frame placement and joint construction boundary

After intrinsic geometry, a separate attachment plan must place the block while
respecting real observed boundaries, chiral frames and acyclic substituents. Zero,
one, two, collinear and independently constraining observed ring boundaries need
different DOF accounting; source-frame anchors alone cannot remove these DOFs.
Fixed atoms remain byte-identical and outside generated variables. Do not fit a
whole ideal/source target and then overwrite known atoms, or independently fit
fused faces/generated islands and splice them together.

Partially observed rings can be measurably nonplanar within existing tolerances.
Never snap their known atoms onto an intrinsic plane. Any generated-only relaxation
of an intrinsic scaffold needs its own frozen model/audit; otherwise record that
placement as unsupported. S0 can inventory those cases without pretending the
later fully planar placement problem is solved.

One problem-level variable map must couple shared faces/atoms, linkers, multiple
blocks and all generated islands through fixed atoms. Unsupported placement returns
a retained refusal/unqualified state, not a guessed pose. Preserving aromatic
faces during later joint search may require a new parameterization or explicit
feasibility constraints; unconstrained Cartesian least squares is not assumed to
preserve the start. Any such route is a distinct, prospectively frozen profile,
not an edit to the R1 solver, its acceptance or saved results.

## 7. Independent audit and comparison design

Retain existing exact transport, complete generated mask, chemical metrics, full
context severe separation, raw/rounded checks, fixed observations, movement bounds
and global L. A labelled embedding-shape audit is ADDITIONAL and separate from
common chemical geometry. It must reject concave/crossed/overlapping faces for this
declared construction family without retroactively changing old R1 validators.
Never reflect observed atoms, regularize failures away, hide a bad rounded state
or select an embedding by native RMSD. Keep every face choice/start/failure/partial
trace, exact context proofs and independent source authentication.

Future controlled experiments must distinguish:

1. Metadata proof correctness (S0), with no coordinates or geometry claim.
2. Intrinsic topology/metric feasibility, independent of protein placement/context.
3. Placement under exact fixed observations, chirality and attachment/linker DOFs.
4. Initializer changes under the same numerical engine, explicitly acknowledging
   changed world-space support if bounds remain start-relative.
5. Topology-preserving versus unguarded refinement under matched declared starts/
   domains; an infeasible guarded start is a refusal, not an undocumented repair.

If initializer-only causality is claimed, freeze a genuinely domain-matched ablation
or report that domain support is confounded. Do not enlarge boxes around a saved
native/comparator witness. Post-hoc witnesses may diagnose feasibility but never
become starts, numeric conditioning or source-selection filters.

The coordinate-free matrix specifies topology and FUTURE geometry-control families,
not executed evidence. A later numerical profile must name exact synthetic inputs,
independent validation implementations, settings/counts, failure denominator and
runtime/test/code hashes BEFORE generating even new intrinsic control coordinates.
Any later tracked-source cohort needs its own prospective source/mask/state/pin
ledger. Reusing the three known systems is retrospective development replay, not
unseen validation; first-cell and old comparator repeats stay explicitly labelled.

## 8. Work packages and hard execution gates

| Stage | Deliverable | Allowed now by this plan? |
|---|---|---|
| S0 implementation | Pure graph/authority/boundary/face contracts, bounded proof/readback and metadata tests | Requires next explicit implementation approval; no coordinate API |
| S1 specification | Complete intrinsic embedding/placement/search numerical profile and exact geometry-control ledger | Separate planning/freeze; not supplied by S0 success |
| S1 implementation | Private constructive geometry, independent shape/physical audit, synthetic tests | Only after complete prospective numerical freeze and explicit approval |
| S2 controls | Declared synthetic intrinsic/placement/search ablations | Only after code/environment/passing-test seal and execution approval |
| S3 sources | Separately declared retained-complex/source comparison | Later gate; no automatic replay/resume of cohort-01/02 |
| H/public/production | H-parent integration, broader chemical qualification, CLI/GUI/default/dependency/data licensing | Unopened and NOT authorized |

Before S0 commit: focused metadata/control tests, legacy graph/authority/codec/
projector/H regressions, Ruff, scoped/source-bound typing and appropriate full-fast,
maps/version/generated/fixture/link/whitespace checks. Preserve the old ambient
814 errors, optional dependency states and WP2F timeout as separate baselines.
Pure planning must not import or call all numerical engines just to inspect labels.

Current documentation task ends with this plan/control matrix and updated handoff.
No implementation, coordinates, new cohorts, scientific passes or closure of old
failures is claimed. Future amendments must be prospective, versioned and explicit,
with all retained negative evidence and source immutability preserved.
