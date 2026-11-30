# S1 v1: intrinsic metric embedding and rigid-planar placement — prospective freeze

Date: 2026-11-30; baseline **cb38ab7**; persistent
`feature/chemical-reconstruction`; version 0.10.2. This freezes a PRIVATE numerical
hypothesis after [S0](chemical-reconstruction-topology-s0-validation.json), not its
implementation, execution or qualification. User approved specification only.
It does not modify R1, the S0 plan/control matrix or old failures. The exact
[input/settings ledger](chemical-reconstruction-topology-s1-controls-v1.json) is
jointly normative: a disagreement blocks work pending a prospective amendment.

## 1. Scope and deliberate limits

Two distinct numerical stages:

1. **Intrinsic:** one fully declared planar cyclic block, 2-D scalar metric fitting
   with oriented bounded-face constraints and independent shape/metric audits.
2. **Source placement:** retain that accepted ring block as a RIGID body and solve
   its source-frame pose jointly with all generated acyclic linker/substituent atoms.
   This prevents re-folding the accepted block during placement; it does not prove
   feasible attachment, correct pocket geometry or native-quality reconstruction.

This first source profile needs exactly one generated-involving cyclic block, ALL
its atoms generated, at most 16 generated atoms overall, an admitted original
CycleConstructionProblem and successful S0 topology-only proof. Known source frame
anchors remain fixed; generated acyclic islands are not placed independently.
Other cycles may be observed/fixed and remain fully audited. Preserve all context.

Partially observed active rings, multiple active cyclic blocks, spiro/shared cyclic
articulations, unsupported planar authority and complex/bridged bounded-face
incidence are explicit `unsupported-profile` outcomes, not chemical infeasibility.
Never generate a virtual replacement for an observed ring atom, snap observations
to a plane or force PRO/puckered rings into this family. This is a bounded research
route, NOT a new protein-only public policy or a restriction/replacement of legacy
support. Broader partial/flexible/multiblock placement needs a later profile.

All S0 outer-face/mirror labels remain in accounting. A face candidate with
`bounded_faces_edge_fused=False` is retained as unsupported BEFORE coordinates, not
silently discarded. Admit at most 16 S0 candidates for the active block; count both
orientation tokens and all eight placement labels before any coordinate call.
More than 32 intrinsic or 256 placement labels refuses the whole numerical work
plan without choosing a favourable subset. No graph/name-specific placement rule.

## 2. External admission and scalar-only numerical boundary

The caller reauthenticates source bytes/identity/state/authority/constraints and
S0 proof using existing owners. It creates TWO sealed views:

- **IntrinsicMetricView:** exact graph identities/elements/aromatic or explicit
  plane authority, S0 rotation/faces/exterior/orientation token, scalar internal
  bonds/angles/constraints and provenance digests. NO source observations, complete
  prepared PDB, ideal Cartesian positions, original/template candidates or references.
- **SourcePlacementView:** the admitted scalar/graph view, exact permitted known
  observations, frame anchors, ownership/context/connections, all source metrics/
  constraints, one accepted intrinsic record and original binding digests. No
  withheld coordinates, ideal Cartesian pose or external candidate/start argument.

Synthetic intrinsic graph controls are a separately tagged geometric scalar-authority
kind. They are not qualified chemical components and cannot enter source placement
as a substitute for an authenticated CycleConstructionProblem. Synthetic source
controls use pinned existing external fixture recipes; only their known observations
and scalars enter the kernel. Hidden ideal/held-out points remain outside it.

Numeric routines cannot use provenance hashes as random seeds or direction choices.
Derive angular targets through existing scalar-authority owners outside construction.
Nonleakage tests must distinguish changed provenance from invariant numeric inputs
under a rigid ideal-frame change. No new chemistry/type tables, licensed rotamers,
native fitting, coordinate overlay, PDBFixer, old proposer/projector, H or force field.

All positive-length intervals must have positive width/lower bound. Periodic torsion,
nonzero plane lower bound and nonzero ordered-stereo requirements wholly internal
to a strictly planar block are unsupported, not silently modelled differently.
Keep every constraint mapped to intrinsic, source-dependent or externally checked
constant roles. Source-only constraints are deferred, never omitted.

## 3. Intrinsic starts: deterministic graph scaffold, no chemical pass assumption

Process canonical S0 candidate order, then orientation tokens **+1, -1**. Exactly
one scaffold/solve attempt per supported label; no perturbation/restart/fallback.
Let `L` be the ordinary median of ALL internal bond targets in angstrom, and
`P` their sum. Each target must exceed 0.10 A. Record exact node/edge/metric order.

For the candidate exterior walk `o[0..m-1]`, set a regular polygon scaffold with
radius `L/(2*sin(pi/m))` and angles `-orientation*2*pi*j/m`. Its exterior is convex
ONLY as an initial drawing; this is not a final exterior-convexity constraint.
Interior vertices solve the uniform-neighbour Dirichlet Laplacian in float64 with
NumPy direct solve, simultaneously in two dimensions. No pseudoinverse, jitter,
ideal overlay or learned seed. Require finite output and maximum absolute equation
residual <=1e-10 A; singular/nonfinite/error or excessive residual retains a failed
label without an optimizer call. If no interior vertices, no linear solve occurs.
Use unnormalized Laplacian rows: diagonal is full graph degree, each unknown
neighbour coefficient is -1, right-hand side is the sum of boundary-neighbour
positions; canonical interior-node order, with both coordinate columns together.

Apply only a proper 2-D rotation/translation so `a=o[0]=(0,0)` and `b=o[1]` lies
on positive x. Do not fix the length of a-b as a gauge. Eliminate x_a, y_a, y_b;
x_b remains a variable within its authoritative bond interval. Other variables
are bounded by `[-P,+P]` A in each intrinsic axis. There are exactly `2*n-3`
variables. No variable represents an observed source atom: source admission already
required the entire active block generated; standalone graph controls have no
observations at all.

Independently check scaffold topology/positive shape margins, orientation, finite
coordinates and variable bounds BEFORE optimization. Metric failure is recorded but
is NOT a passing-parent requirement. A degenerate, crossed, collapsed, insufficient-
margin or wrong-face scaffold refuses its label, with no alternative drawing.
Tutte-type drawings can collapse on general two-connected graphs; S0 proof alone
does not guarantee this scaffold or its margins will succeed.

## 4. Intrinsic objective and constraints

All weights are one. Objective is the sum of squared normalized residuals, in
canonical coverage order:

- Every internal bond: `(length-target)/0.10 A`.
- Every internal angle, including fused-junction/exocyclic neighbour pairs whose
  three atoms are inside the block: `(angle-target)/12 degrees`.
- Wholly internal declared bounded distance/ring-closure/angle intervals:
  `(value-midpoint)/halfwidth`; exclusions retain both lower and upper violations
  as in the unchanged R1 convention. Plane residuals are zero by construction,
  retained as declared coverage, not taken as evidence of valid ring topology.
- Eligible internal nonbonded pairs: `max(0,0.7 A-distance)/0.7 A`, excluding only
  self and authoritative 1-2/1-3 graph neighbours.

Hard inequality functions additionally require every metric/declared interval and
the same 0.7 A separation. Express lower/upper inequalities separately, normalized
by the same tolerance/halfwidth; never remove a finite upper exclusion bound.
All scalar length data are converted once to angstrom; angles remain degrees and
ordered stereo remains the existing normalized DIMENSIONLESS convention.

For a metric target T and tolerance d, hard rows are `(v-(T-d))/d` and
`((T+d)-v)/d`. Bounded declared distance/angle/ring-closure rows use halfwidth
instead of d. Exclusions use `(v-lower)/lower` and `(upper-v)/upper`, matching
their separate R1 residual normalizers. Plane rows are `1-signed_distance/upper`
and `1+signed_distance/upper` per additional point, not a nonsmooth max row.
Ordered-stereo rows use `(orientation*ordered_stereo_volume-minimum)/minimum`;
its objective is the squared lower-bound violation as in R1, not a target volume.
Separation uses `(distance-0.7)/0.7`. Cube rows divide signed distance to their
respective boundary by 8 A. These normalizations do not alter the independent
acceptance bounds. Existing `measurement.py` angle/unit-vector degeneracy and
ordered-stereo conventions remain canonical, not a new determinant in A cubed.

Construction-shape inequalities are separate research priors, not new observed
chemical constraints:

- For each oriented bounded face, every edge (a,b) and every other face vertex c:
  `orientation*cross2(b-a,c-a)/L^2 - 1e-4 >= 0`. Full half-space conditions,
  not just successive-turn signs. No such condition on the exterior boundary.
- Distinct vertices have distance at least `1e-6*L`; nonincident graph segments
  have distance at least `1e-6*L`, with squared-distance inequalities normalized
  by L^2. Shared vertices/identical shared edges are not fictitious collisions.

Final independent shape audit ALSO checks complete face incidence, orientation,
segment intersections, vertex coincidence and face-interior overlap/containment.
Do not assume local inequalities imply a globally valid fused embedding. A solver
return that passes its own inequalities but fails this audit is rejected.

Use float64 comparisons without a hidden epsilon relaxation of physical, shape or
cube bounds. Boundary contact is an intersection unless it is the declared common
vertex or common edge; adjacent segments may meet only at that vertex, not overlap
in their interiors. Bounded-face interiors must be disjoint; shared edges/vertices
are allowed exactly as declared by S0. With convex bounded faces, test containment
by halfspaces on all vertices plus boundary intersections, not just edge crossings.
Degenerate signed crosses/distances cannot receive a favourable tolerance rescue.

## 5. Frozen numerical method and work accounting — both stages

One SciPy `minimize(method='SLSQP')` call per admitted start: `jac='2-point'`,
`maxiter=600`, `ftol=1e-10`, `finite_diff_rel_step=1e-6`, `disp=False`, `workers=1`.
Bounds are finite. Use one canonical inequality-vector dict, no equality functions
after intrinsic gauge elimination; no supplied analytic constraint Jacobian.
SciPy's two-point constraint differences use the same relative-step option.
An unsupported effective option/version is environmental unavailable/configuration
failure, not an excuse to omit it silently. Record actual NumPy/SciPy/Python/BLAS/
platform and effective arguments in a sealed execution snapshot.

At most **100,000 total optimizer callbacks per branch**, counting objective and
inequality callbacks separately, INCLUDING all finite-difference and invalid
callbacks. Count the blocked 100,001st call but do not evaluate it. Initial/final
external audits have separate counters and do not consume this optimizer budget.
Each objective residual vector and hard-inequality vector must be <=65,536 scalars
before allocation/dispatch. Inherited S0/R0 graph/variable/chemical/parser budgets
remain unchanged. Refuse oversize work; do not truncate pairs, faces or constraints.

No robust reweighting, hidden positional regularizer, energy minimizer, reflection,
repair/retry, early first-success stop, best-native selection or second optimizer.
Degenerate angle/plane/stereo arithmetic, nonfinite data, singular solve or invalid
return fails the labelled branch; never substitute zero penalties. Unexpected
errors/interrupts abort visibly with durable complete-prefix/last-finite evidence.
Partial evaluations are NOT full proposals or native scores. Missing dependencies
are unavailable, not chemical infeasibility.

SLSQP does not promise feasible intermediate iterates. Record callbacks/iterates
as unqualified diagnostics; acceptance depends on independent FINAL checks. The
intrinsic phase is shape-constrained optimization, not a proved feasible trajectory.

## 6. Source placement: rigid ring and all flexible generated islands jointly

Only intrinsic records with solver success AND independent RAW/ROUNDED metric,
shape, bounds and transport passes enter this stage. Retain all such labels, not
only the lowest objective. Use their RAW intrinsic points; rounded intrinsic points
are an audit, never a silent replacement. Let c be their arithmetic centroid and
q_i=p_i-c. This is intrinsic recentering, not a fit to a target or native pose.

Use the unchanged observed source frame from the admitted anchors (a,b,c): origin
O at a, e1=unit(b-a), e3=unit((b-a) cross (c-a)), e2=e3 cross e1. Require the
existing finite/nondegenerate frame checks. For each intrinsic record, exactly eight
placement labels `(sign,k)=(+,0..3),(-,0..3)`:

- Seed rotation `R_s=Rot_x(k*pi/2) * (I if sign=+ else Rot_y(pi))` in this frame.
- Seed centroid translation `t_s=(2*L, sign*L/2*cos(k*pi/2), sign*L/2*sin(k*pi/2))`.
- Ring points are `O + E*(t + R_s*Exp(w)*[q_x,q_y,0])`, with E's columns e1/e2/e3.
  Unknowns t are centroid coordinates, w is an exponential-map rotation vector.
- Every generated acyclic atom has its own independent 3-D source-frame variable.
  Seed these by a weighted graph Dirichlet solve (weights 1/ell_edge^2) with known
  target observations and the GENERATED ring seed as mathematical boundaries.
  Ring seeds are not reclassified as observed/fixed source atoms. Solve all acyclic
  variables together; the equation residual must be <=1e-10 A^-1.
  The Laplacian diagonal is the sum of incident heavy-edge weights, off-diagonal
  entries are negative edge weights and RHS sums weighted boundary positions.
  Canonical acyclic-node rows, x/y/z columns together; no rescaling of rows before
  reporting the declared residual. Singular/disconnected systems fail without a
  pseudoinverse, fallback anchor or guessed context bond.
- Add to acyclic atom j (canonical order) the deterministic offset
  `sign*Rot_x(k*pi/2)*(ell_j/2)*(cos(theta),sin(theta),(-1)^j/2)`,
  theta=2*pi*(j+1)/(n_acyclic+1); ell_j is the median of its incident heavy-bond
  targets. No acyclic atoms means no such solve/offset.

There are `6+3*n_acyclic` placement variables. t and each acyclic coordinate are
bounded to [-8,+8] A; w components to [-pi,+pi]. Exp uses Rodrigues coefficients
sin(theta)/theta and (1-cos(theta))/theta^2; below theta=1e-8 use their Taylor series
through theta^6. All eight starts have w=0 initially. The cube contains the radius-pi
axis-angle ball, so each seed rotation permits all proper rotations of its fixed
intrinsic body; there is no per-start angular cone. No quaternion normalization,
improper reflection or post-hoc alignment.

Hard constraints require EVERY generated ring and acyclic coordinate in the same
source-frame **[-8,+8]^3 A cube anchored at O**, for all starts. This is NOT the
R1 8 A own-initializer ball and not an intrinsic-body box. A seed outside variable/
world-coordinate bounds is a retained seed-domain refusal; no clipping or new seed.
Raw and 0.001 A source-Cartesian rounding must independently remain in this cube.
Report own-start movement as a diagnostic, not as a substituted domain definition.

The objective retains ALL original R0/R1 normalized metrics, constraints and full
context separation, including fixed and rigid-block constants, in original order.
Hard constraints require all active metric/constraint intervals, normalized stereo,
two-sided per-point planarity and separation, plus the generated-coordinate cube.
Externally check every all-observed and rigid-block constant before dispatch and
retain its coverage/objective contribution; do not give SLSQP zero-Jacobian rows
merely to represent already checked constants. Any constant conflict refuses that
source branch. New prior does not relax chemical or observed constraints.

Include ALL eligible generated/generated and generated/observed separation pairs;
do not crop context or reuse R1 initializer-relative far-pair proofs. Full pair count
must fit the declared vector budgets or work-refuse. This also defines objective
behaviour for infeasible trial iterates outside nonlinear world-cube constraints.
No empirical opaque-context bonds or undocumented 1-3 exclusions.

Independent source audit uses complete fixed+generated geometry, existing exact
identity/transport and scalar/global-L owners, BOTH raw/rounded and ALL context.
Also verify rigid transform transport/proper rotation, the declared intrinsic face
proof and raw/rounded shape using the transported plane basis, not a fitted new
ring plane. Keep the original 0.05 A plane tolerance, 0.7 A severe separation and
all chemical bounds. Fixed source bytes, positions, occupancy, state and links never
change. A failed existing observed PRO plane is not corrected by this profile.

Raw rotation orthogonality and determinant +1 use max absolute error <=1e-10;
recomputed raw transport uses max coordinate error <=1e-10 A. Rounded transport
must equal independently rounded raw transport exactly; do not demand an exactly
rigid rounded body. These transport tolerances do NOT widen chemical/shape/domain
acceptance. Ordered residuals use `math.fsum` for squared-sum selection; all metric
rows precede declared constraint rows, then canonical exact-identity separation
pairs. Hard rows follow that coverage, lower before upper, then shape or cube rows;
shape order is S0 bounded-face order, walk-edge order, canonical vertex order,
then canonical distinct-vertex pairs and normalized nonincident edge pairs. Cube
rows are canonical generated-atom order, x/y/z, lower then upper. Constant rows
retain their original coverage indices even when absent from the optimizer vector.

## 7. Independent acceptance, selection and saved evidence

Intrinsic candidate selection is NOT a source qualification. Keep every supported/
unsupported/failed label. Intrinsic raw/rounded use float(format(value,'.3f')) in
their own frame for audit; source rounding is separately applied in source Cartesian
axes. Neither rounding is fed back as a new initializer or repair.

A source label qualifies only with solver success, complete exact generated mask,
independent raw/rounded chemical/global-L/shape/cube/transform/transport passes and
unchanged observations. Select ONLY after all declared labels return, ordered by
`(raw full-source sum of squares, raw max own-start movement, S0 candidate index,
orientation index [+ before -], placement index [+0..+3,-0..-3])`. No source/native
RMSD, symmetry permutation or native-based face/start choice. If no label passes,
retain rejected/no selection; not infeasible chemistry. Selection remains private
declared-heavy-geometry-only, NOT H-parent/MD/general/public approval.

Save views, bindings, face/label order, seed equations, gauges, intrinsic/placement
parameters, all coordinates/rounding, objective/inequality vectors, callback/iteration
counters, statuses/messages, constant/dependent coverage, physical/shape findings,
transform/domain checks and partial/abort evidence. Counters are observed metadata,
not an optimizer-trajectory proof. Exclusive project-owned roots; no adoption/resume.
Atomic completion manifest/hashes and no-replace publication follow existing private
research conventions; no PDB or public bundle output.

Independent readback reauthenticates external source/authority/views and all formulas,
gauges, constraints, transform/rounding/domain/selection without calling constructors,
direct solves, optimizer or fixture generator. Arithmetic checking of a saved
transport equation is not permission to materialize an alternate pose. A separate
deterministic initializer-only replay disables optimizer/comparator/reference access;
replay is not independent sampling or the constructor-free audit.

## 8. Exact controls and causal limits

The ledger fixes FIVE intrinsic scalar problems (four feasible-designed ring/fused
graphs and one metric-contradiction negative), FIVE literal audit-predicate inputs,
EIGHT synthetic source recipes and FOUR transport/failure-control recipes. These
are planned inputs, not executed tests or outcomes. Literal points belong only to
validator INPUT fixtures, never initializers. Pinned synthetic helpers stay external
to construction. No coordinate fixture generation or numerical call occurred while
writing this specification.

Prospective expected failures concern deterministic admission/predicate faults, not
a required optimizer pass rate. Positive-design controls may still fail; retain all
failures without changing masks, shapes, bounds or budgets. Every unsupported face/
profile label stays in its denominator. Exact labels are fixed before dispatch;
intrinsic failure marks its eight placement labels `not-attempted-intrinsic-unqualified`,
not eight fabricated trials. Implementation unit fault injection is separately
labelled and never counted as scientific sampling.

This is a DIFFERENT profile from R1: shape prior, constrained optimizer, rigid body,
starts and domain all change. No initializer-only/weights-only causal superiority
claim is permitted. The common source cube matches eight placement starts FOR ONE
fixed intrinsic record; it does not establish matched R1 domains or identical
domains for metrically different intrinsic solutions. Any domain-matched Cartesian/
unguarded ablation needs its own prospective declaration. This first control ledger
does NOT authorize rerunning R1 or the old 30 native cells as an extra comparison.

## 9. Implementation/execution gates and unchanged negatives

Implement only after explicit implementation approval following this freeze. The
first slice should define scalar views, admission/label/coverage contracts and
independent shape predicates, WITHOUT generating starts merely to test transport.
Then implement intrinsic and placement stages separately with the declared controls.
Do not create public Strategy/CLI/GUI/default/dependency replacements or weaken
parser budgets. Use existing authority, identities, DatRecord/variant owners if
later integration is separately approved; no ad-hoc scientific reimplementation.

Before scientific control execution: focused/legacy boundary/full-fast tests,
Ruff, scoped/source-bound typing, exact profile/ledger/code/resource/runtime/JUnit
hashes and maps/version/generated/fixture/link/whitespace checks. S0 metadata success
is not execution permission. Existing synthetic unit tests under an approved
implementation are labelled separately from a retained scientific control run.
New numerical controls need separate execution approval and a sealed new snapshot.
No native cohort is declared here; S3 needs a new prospective input/identity/mask/
state/byte ledger, with old known-case repeats explicitly retrospective.

Old R1 failures/conditional PRO gains, two fixed-source conflicts, ambient baseline
815 (historical 814, reproduced by old-code shadow control), optional dependencies
and WP2F timeout remain visible. No H-parent/general/native/MD/source-coverage/public/
default/dependency/production/license qualification, release or main merge follows
from this unexecuted profile. Any changed seed, margin, solver, metric, domain,
scope, control or budget requires an explicit prospective amendment before new trials.
