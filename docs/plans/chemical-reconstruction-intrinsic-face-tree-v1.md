# FT1: face-tree cyclic-polygon initializer — prospective amendment only

Date **2026-12-01**, baseline **53316fa**, persistent
`feature/chemical-reconstruction`, version 0.10.2. User approved this specification,
NOT implementation or trials. FT1 is a separate private INTRINSIC numerical profile,
not an edit to [S1 v1](chemical-reconstruction-topology-s1-v1.md), its ledger, code
or [failed unit results](chemical-reconstruction-topology-s1-intrinsic-validation.json).
The [exact settings/control ledger](chemical-reconstruction-intrinsic-face-tree-controls-v1.json)
is jointly normative; disagreement blocks work pending an explicit prospective
amendment.

## 1. Hypothesis and limits of the diagnosis

The [read-only diagnosis](chemical-reconstruction-intrinsic-fused-diagnosis-v1.json)
shows that v1's convex exterior scaffold puts fused junctions in the chart A+B=E.
The authoritative lower-A/lower-B/upper-E hard rows then sum identically to -5 or
-7 for the tested 5/6 and 6/6 inputs. Their exact analytic linearization cannot be
feasible in that chart. Desired target triples instead satisfy A+B+E=360 degrees.
This is not global infeasibility or a proved sole cause of SLSQP status 8.

FT1 builds each bounded face from its own edge metrics and joins faces across their
shared edge on opposite sides. For the regular fused controls this predicts the
desired reflex exterior junction, without prescribing a concave exterior wall or
dropping the exterior-neighbour angle. This is a geometric hypothesis, not a
generated witness or guaranteed optimizer/geometry pass. No construction ran while
writing this amendment. Global overlap, incompatible angles or other seed failures
remain possible and must be retained, not repaired.

There is **no** named-residue/ideal-template/rotamer rule. Different edge lengths
are admitted through scalar geometry, not an all-equal-bond replacement chemistry.
This bounded research family is not generic planar-graph support or a new
protein-only public restriction. Legacy whole-complex support remains unchanged.

## 2. Unchanged numerical/chemical contract

Inherit S1 v1's authenticated source/scalar boundary, exact identities, S0 proof,
one fully generated active planar cyclic block, <=16 generated atoms, all retained
context and explicit partial-ring/nonplanar/multiblock/spiro limitations. Source
placement is NOT implemented/authorized by FT1. Synthetic geometric controls remain
separate from chemical/source authority and cannot be promoted to source requests.

Preserve **all** authoritative internal bonds and unordered neighbour-pair angles,
including junction exterior-neighbour pairs, declared normalized constraints and
all eligible non-1-2/non-1-3 separation terms. No interval relaxation, constraint
deletion, reweighting, reflection, source repair or native-based selection.
Physical tolerances stay **0.10 A / 12 degrees / 0.05 A / 0.7 A**; stereo stays
the canonical dimensionless ordered convention. Existing torsion/internal-stereo/
plane-bound unsupported cases remain unsupported. No new chemistry knowledge table.

Same variables: canonical block nodes x/y, omit x_a,y_a,y_b, where a/b are the
FIRST TWO nodes of the original S0 EXTERIOR walk, NOT the root-face edge. x_b
remains variable within its authoritative target +/-0.10 A. Other coordinates
stay [-P,+P] A, P the old ordinary sum of all unique block bond targets. Shape
scale L stays the old ordinary median of those targets. Do not silently substitute
a per-face perimeter/median in the optimizer domain or shape inequalities.

Same objective, hard rows, scalar ordering, bounded-face margins and independent
global crossing/coincidence/containment checks. Exterior convexity is still NOT
constrained. Same one-call SLSQP: method SLSQP, jac 2-point, maxiter 600,
ftol 1e-10, finite_diff_rel_step 1e-6, disp false, workers 1; supported effective
arguments/runtime must be recorded before coordinates. Same 100,000 combined
objective+inequality callbacks/branch, with blocked 100,001st counted/not evaluated,
and <=65,536 scalars per objective-residual/inequality vector. No analytic Jacobian
substitution, extra optimizer or feasibility-restoration solve in THIS profile.

Same raw AND independently 0.001 A-rounded metric/shape/gauge/bounds checks plus
solver success for intrinsic_passed; same zero hidden acceptance slack. All passing
intrinsic labels retained, no best-native or best-objective pruning. Still no
source geometry/global-L/H-parent/MD/public/default/production qualification.

## 3. Metadata-only family admission and deterministic tree

Authenticate each S0 candidate first; keep its original candidate index and both
orientation labels, + before -. Candidates with bounded_faces_edge_fused=false
remain unsupported BEFORE coordinates, as in v1. For the remaining bounded faces:

1. Define the weak dual: one vertex per bounded facial walk; an edge iff two faces
   share exactly one undirected graph edge. Their shared darts must be opposite.
2. Require the dual connected and acyclic. A single face is a valid one-vertex tree.
   No spanning-tree selection from a cyclic dual, no SSSR or longest-cycle guess.
3. Root at the lexicographically smallest directed canonical bounded walk (its S0
   face index identifies it). Breadth-first traversal, neighbours sorted by their
   S0 face index, gives the ONLY assembly order.
4. Verify combinatorially, before coordinates, that the root covers its vertices
   and every child intersects the UNION of earlier faces exactly in the two
   endpoints of its parent shared edge. All other child vertices must be new.
   The face union and edge union must exactly cover the active block.
5. Require <=14 bounded faces, <=16 block nodes and inherited graph/label budgets.
   Count all original candidate/orientation labels before any numerical work;
   >16 candidates / >32 intrinsic labels refuses the whole work plan, no truncation.

Dual cycles, disconnected duals, inconsistent aliases/darts or child reuse beyond
the shared edge are **unsupported-profile** or invalid-proof outcomes, not chemical
infeasibility. No fallback to v1's exterior polygon/Dirichlet or alternate tree/root.
These extra numerical-family limitations are explicit: e.g. the old scalar K4
direct-solve probe has a cyclic bounded-face dual and is not an FT1 seed case.
Do not silently remove such labels from denominators or broaden public input policy.

## 4. Local face construction: prescribed-edge minor-arc cyclic polygon

Use the exact directed S0 bounded walk v[0..m-1]; edge i connects v[i] to
v[(i+1) mod m]. Let ell_i be that unique authoritative bond TARGET in A, not an
angle-derived or observed/ideal distance. Require every ell_i>0.10 A and finite.
Each face is constructed ONCE per candidate/orientation, in tree traversal order.
No input-file hashes, references or atom names choose direction or numeric seeds.

First require the STRICT target polygon inequality max(ell)<sum(other ell), with
math.fsum and finite totals; ties for the maximal entry use the first face-edge
index. Failure is a target-polygon seed refusal, not generally
a proof that tolerance intervals or chemical geometry are infeasible. A degenerate
equality is refused too; never shorten an edge or use tolerance endpoints as seeds.

Define the scalar function, evaluated with math.asin and math.fsum:

`F(R) = sum_i 2*asin(ell_i/(2*R))`.

Use ONE fixed bracket `R_lo=max(ell)/2`, `R_hi=math.fsum(ell)`. Require finite
positive endpoints, valid asin arguments (0<argument<=1), `F(R_lo)>2*pi` and
`F(R_hi)<2*pi`. No clipping invalid arguments or doubling/searching another bracket.
If the low-end condition fails, record `minor-arc-face-family-unsupported`: a
centre-outside/on-edge cyclic polygon may exist, but that is a different family.
Do not call this failed chemical feasibility or use a major arc silently.

Exactly **64 bisection rounds**, after the two bracket evaluations: midpoint is
`lo+(hi-lo)/2`; if F(mid)>2*pi replace lo, otherwise replace hi. No early stop,
Newton step, jitter or retry. Floating-point midpoint stagnation is recorded and
does not authorize a new bracket; all 64 rounds still count. Choose the LAST
evaluated midpoint as R and retain its individual theta_i=2*asin(ell_i/(2*R)).
Require `abs(F(R)-2*pi)<=1e-12` radians and
`hi-lo<=1e-12*max(1,R)` A. Failure is a numerical seed refusal.
Also require every chosen theta_i and the actual closing sweep
`2*pi-math.fsum(theta[:-1])` strictly in (0,pi); an unrepresentable boundary
solution is refused, not clipped into the centre-inside family.
There are at most **66 scalar F evaluations/face**, **924/label** for 14 faces,
and **29,568/full work plan** for 32 labels. The blocked 925th/29,569th is counted
but not evaluated; per-face excess likewise blocks its 67th call. These are scalar
initialization counters, separate from optimizer callbacks, not extra solver starts.

For orientation s in (+1,-1), phi_0=0 and
`phi_j=s*math.fsum(theta_i for i<j)`; local vertex j is
`(R*cos(phi_j), R*sin(phi_j))` in float64. No ideal/regular-polygon overlay, local
metric optimizer, observed fit or hidden angle table. The polygon is cyclic, not
necessarily regular; ALL authoritative angle targets remain unchanged downstream.
The closing vertex is the ORIGINAL v[0], not a new almost-duplicate vertex. Do not
shift a last edge to force closure. Independent edge checks below detect root error.

## 5. Shared-identity assembly and proper gauge

Use the root's local coordinates as the initial global intrinsic points. For a
child whose directed shared edge is u->v, its local vector d=q_v-q_u and the
already placed parent vector D=p_v-p_u must be finite/nonzero. Compute the proper
rotation sending d/|d| to D/|D| and the positive similarity scale kappa=|D|/|d|.
Require `abs(kappa-1)<=1e-8`, determinant +1 and orthogonality errors <=1e-10.
For each NEW child vertex w set `p_w=p_u+kappa*Rot*(q_w-q_u)`.

The shared u/v coordinates are reused EXACTLY, not reinserted, averaged or overwritten.
They are generated mathematical assembly boundaries, not new observed source atoms.
Because parent/child darts are opposite and both local walks have orientation s,
proper transport places the two face interiors on opposite sides of the common
edge. No per-child reflection or favourable side selection. Save transforms and
their defining shared endpoints, not just a final point array.

After all faces, require every unique block edge length to differ from its own
target by <=`1e-8*max(1,target)` A. This is an INITIALIZER construction-quality
check, not a replacement chemical tolerance or a final acceptance widening.
No local face adjustment, closure optimizer, least-squares stitch or averaging.
If any face/order/transport/edge check fails, retain the exact labelled complete
prefix and fail the seed, WITHOUT trying a different tree, root, order or old seed.

Only then apply v1's proper 2-D gauge using a/b from the ORIGINAL exterior walk.
No length fixing: keep x_b as computed and then as an optimizer variable. Check
full independent global seed shape and original variable bounds before SLSQP;
failures stay seed refusals without clipping. Global overlap can occur even for a
dual tree and must be rejected; opposite sides of each parent edge alone do not
prove a globally correct embedding. Metric/angle/separation failure is still recorded
but is not a new passing-parent requirement, as in v1. No exterior chart wall.

Log the saved seed/final junction A/B/E values and interval identity diagnostics.
These are diagnostics only: do not auto-flip, drop labels, impose a concavity prior
or change metric rows using them. Predicted chart repair is not itself acceptance.

## 6. Trace and resource amendment, not hidden extra evaluations

Retain local edge order, input lengths, all 66 radius evaluations/brackets, angular
closure residuals, local points, tree/alias proof, traversal prefix, child transforms,
global pregauge/gauged points, seed quality and initial audit. Unsupported/refused
labels retain their reason and zero unexecuted solver calls. Invalid values are
described in findings, not serialized as NaN or zero residual substitutes.

In addition to v1's callback counts and last-finite vectors, store EVERY SciPy
major-iteration callback x as a diagnostic checkpoint, using signature callback(xk),
not an intermediate-result interface that could request extra evaluations. It MUST NOT call
objective/inequality/geometry/finite differences or alter x. It records only its
monotonic index, exact finite x, current objective/inequality call counters and
last-finite callback kind. Duplicate iterates are allowed. Max **600** records;
blocked 601st counted/not saved and aborts as a trace work limit, never truncation.
This is not the complete FD/line-search/QP/Jacobian history and must not be called one.

Use canonical UTF-8 NDJSON sidecars: sorted keys, compact separators, allow_nan=false,
one newline per record. Max **4096 bytes/line**, **3 MiB/branch iteration sidecar**,
**256 MiB/owned run** including all payloads and sidecars. Bound bytes before writing,
flush/fsync each record, retain prefix on error and write no ready manifest on any
limit/failure. Counters/trace-limit outcomes are telemetry, not chemistry. Keep the
old 64 MiB/2,000,000-node/depth-64 individual DTO codec limits; do not embed all
sidecars into an oversized result or weaken parser limits. Completion manifest
hashes/counts all sidecars; exclusive roots/no-replace publication/no resume persist.

## 7. Independent readback and causal limits

A separate FT1 envelope must bind its profile/ledger, exact scalar authority, S0
candidate and runtime. Old v1 readers must reject FT1 kind/revision, not reinterpret
its seed as a v1 exterior-polygon result. Existing scalar/authority/measurement/shape
owners are reused; old scientific evidence and polymorphic variants are not rewritten.
Shared pure arithmetic may be factored only under compatibility tests, not by
silently changing v1 semantics. There is no public Strategy/CLI/GUI registration.

Independent saved readback authenticates scalar inputs and tree/alias/dart/order;
checks recorded root-bracket signs, 64 midpoint updates and final radius/edge/angle
equations, positive proper transports, reused endpoints, full graph coverage, gauge,
raw/rounded acceptance and trace/manifest/counter bounds. It calls NO bisection loop,
initializer, direct solve or optimizer to produce another seed. Arithmetic checks
on saved scalar/coordinate records are not a constructor replay. Optimizer-vector
trace re-evaluation remains distinct from independent physical acceptance. An
initializer-only replay, if later approved, is separately labelled, not sampling.

On commonly eligible inputs the intrinsic objective/solver/variables/bounds/physical
checks are unchanged. FT1 nevertheless adds family/construction checks and trace
I/O, so no blanket initializer-only causality or matched-work/scope claim across
all inputs. No native RMSD/ideal witness enters starts or selection. Existing known
fused cases are retrospective. A future paired comparison must declare common
eligibility, exact input hashes and costs, and retain every refusal/failure.

## 8. Controls, implementation and execution gates

The exact ledger lists **nine scalar inputs**: the five unchanged v1 definitions
(known retrospective controls) plus heterogeneous-edge fused 6/6, a three-face
hexagon tree, dual-cycle K4 and centre-outside triangle. These are geometric planning
inputs, not chemistry or executed coordinate controls. Additional non-numerical
failure/trace recipes freeze deterministic guards; positive-designed cases have NO
mandatory optimizer success rate. Existing literal shape controls and source
admission controls are inherited, not new source requests or permission to run them.

Next approval is IMPLEMENTATION ONLY: first typed FT1 family/tree contracts and
independent scalar/root/transport audit rules, then the numerical initializer and
trace plumbing under explicit implementation-unit scope. Do not auto-run even
synthetic starts merely because this document exists. Retained scientific control
execution, comparisons, native cohorts and source placement each require separate
approval and a new sealed code/input/runtime/profile/ledger/JUnit snapshot. Old
v1 preflights are stale for any changed code. No release/main merge or broader
source/native/H-parent/MD/public/default/dependency/production/license qualification.
