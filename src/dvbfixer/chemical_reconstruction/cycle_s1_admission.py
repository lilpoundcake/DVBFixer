"""External source-to-scalar S1 adapter. Never an initializer or coordinate engine."""
from __future__ import annotations

from dataclasses import replace
from itertools import combinations
from typing import Literal

from dvbfixer.domain.structure_identity import ExactAtomRef

from .contracts import Constraint, ConstraintKind, Unit, digest_record
from .cycle_audit import chemical_adjacency
from .cycle_contract import CycleConstructionProblem
from .cycle_s1_contract import (
    MAX_SCALARS,
    S1Admission,
    S1Binding,
    S1CoverageTerm,
    S1IntrinsicView,
    S1Label,
    S1SourceContext,
    constraint_sizes,
)
from .cycle_topology_plan import CycleTopologyPlan, audit_cycle_topology_plan


def _binding(problem: CycleConstructionProblem, topology: CycleTopologyPlan) -> S1Binding:
    if type(problem) is not CycleConstructionProblem or type(topology) is not CycleTopologyPlan:
        raise ValueError("s1-typed-original-problem-and-topology-required")
    # Recheck admitted authority/coverage through its existing owner. Complete
    # source-byte authentication is still the external caller's responsibility.
    problem.__post_init__()
    audit_cycle_topology_plan(problem, topology)
    return S1Binding(problem.digest, topology.digest, problem.source.digest,
        problem.source.source_sha256, topology.observations_digest, topology.state_authority_digest,
        topology.constraints_digest, topology.context_connections_digest)


def _normalized(q: Constraint) -> Constraint:
    if q.unit != Unit.NANOMETER:
        return q
    return replace(q, unit=Unit.ANGSTROM, lower=None if q.lower is None else 10*q.lower,
                   upper=None if q.upper is None else 10*q.upper)


def _derive(problem: CycleConstructionProblem, topology: CycleTopologyPlan, binding: S1Binding) -> S1Admission:
    def unsupported(reason: str, count: int = 0) -> S1Admission:
        return S1Admission(binding, "unsupported-profile", (reason,), count)

    if topology.status == "budget-refused":
        return S1Admission(binding, "work-refused", topology.reasons, 0)
    active = tuple(b for b in topology.blocks if b.generated_nodes)
    if len(active) != 1:
        return unsupported("s1-requires-one-active-cyclic-block")
    chosen = active[0]
    count = chosen.enumeration.candidate_count
    if chosen.family not in {"aromatic-plane-candidate", "explicit-planar-group-candidate"}:
        return unsupported("s1-unsupported-planar-authority:"+chosen.family, count)
    if chosen.fixed_nodes:
        return unsupported("s1-partially-observed-active-ring", count)
    if "shared-cyclic-articulation-placement-unqualified" in chosen.placement_notes:
        return unsupported("s1-shared-cyclic-articulation-placement", count)
    if topology.status != "planned-topology-only":
        return unsupported("s1-topology-not-planned-only", count)
    if count > 16:
        return S1Admission(binding, "work-refused", ("s1-active-candidate-label-budget",), count)
    embeddings = chosen.enumeration.embeddings
    if not embeddings or len(embeddings) != count:
        return unsupported("s1-missing-complete-face-alternatives", count)
    block = topology.inventory.blocks[chosen.block_index]
    ring_atoms = tuple(topology.nodes[i] for i in block.nodes)
    ring = {a.identity for a in ring_atoms}
    generated = set(problem.coverage.variables)
    constraints = tuple(_normalized(q) for q in (*problem.source.constraints, *problem.extra_constraints))
    for q in constraints:
        if q.kind == ConstraintKind.TORSION or q.kind == ConstraintKind.PLANARITY and q.lower not in {None, 0.}:
            return unsupported("s1-unsupported-constraint-bounds-or-kind", count)
        if q.kind not in {ConstraintKind.PLANARITY, ConstraintKind.STEREO_FRAME, ConstraintKind.STEREO_LIGANDS}:
            if (q.lower is None or q.upper is None or q.upper <= q.lower
                    or q.kind != ConstraintKind.ANGLE and q.lower <= 0):
                return unsupported("s1-positive-width-positive-bounds-required", count)
        if set(q.atoms) <= ring and q.kind in {ConstraintKind.STEREO_FRAME, ConstraintKind.STEREO_LIGANDS}:
            return unsupported("s1-internal-nonzero-ordered-stereo", count)
    metric_indices = tuple(i for i, m in enumerate(problem.coverage.metrics) if set(m.atoms) <= ring)
    constraint_indices = tuple(i for i, q in enumerate(constraints) if set(q.atoms) <= ring)
    metrics = tuple(problem.coverage.metrics[i] for i in metric_indices)
    if any(m.kind == "bond" and m.target <= .1 for m in metrics):
        return unsupported("s1-nonpositive-intrinsic-gauge-bound", count)
    intrinsic = S1IntrinsicView(binding, block, ring_atoms,
        tuple(b for b in topology.bonds if b.atoms in block.edges), metrics,
        tuple(constraints[i] for i in constraint_indices), metric_indices, constraint_indices, embeddings)
    order = tuple(sorted({o.identity for o in problem.source.observations} | generated))
    if len(order) > 100000:
        return S1Admission(binding, "work-refused", ("s1-total-point-budget",), count)
    adjacent = chemical_adjacency(problem.source)
    excluded = {a: {a} | adjacent.get(a, set()) |
                {c for b in adjacent.get(a, set()) for c in adjacent.get(b, set())} for a in generated}
    indices = {a: i for i, a in enumerate(order)}
    pairs = []
    pair_count = 0
    for i, a in enumerate(order):
        seconds = order[i+1:] if a in generated else tuple(b for b in sorted(generated) if b > a)
        for b in seconds:
            owner, other = (a, b) if a in generated else (b, a)
            if other not in excluded[owner]:
                pair_count += 1
                if pair_count <= MAX_SCALARS:
                    pairs.append((i, indices[b]))
    base_residuals = len(problem.coverage.metrics)+sum(constraint_sizes(q)[0] for q in constraints)
    if pair_count+base_residuals > MAX_SCALARS:
        return S1Admission(binding, "work-refused", (f"s1-source-residual-budget:{pair_count+base_residuals}",), count)

    def term(kind: Literal["metric", "constraint", "separation"], index: int,
             atoms: set[ExactAtomRef], sizes: tuple[int, int]) -> S1CoverageTerm:
        role: Literal["fixed-only", "rigid-constant", "source-dependent"]
        role = "fixed-only" if not atoms & generated else "rigid-constant" if atoms <= ring else "source-dependent"
        return S1CoverageTerm(kind, index, atoms <= ring, role, *sizes)

    coverage = tuple([term("metric", i, set(m.atoms), (1, 2)) for i, m in enumerate(problem.coverage.metrics)]
        + [term("constraint", i, set(q.atoms), constraint_sizes(q)) for i, q in enumerate(constraints)]
        + [term("separation", i, {order[a], order[b]}, (1, 1)) for i, (a, b) in enumerate(pairs)])
    hard_count = sum(t.inequality_count for t in coverage if t.placement == "source-dependent")+6*len(generated)
    if hard_count > MAX_SCALARS:
        return S1Admission(binding, "work-refused", (f"s1-source-inequality-budget:{hard_count}",), count)
    context = S1SourceContext(binding, topology.nodes, topology.bonds, problem.source.observations,
        problem.coverage.variables, problem.anchors, problem.coverage.metrics, constraints, problem.source.connections,
        problem.coverage.unassessed_context, order, tuple(pairs), coverage)
    labels = []
    internal_pairs = sum(t.intrinsic for t in coverage if t.kind == "separation")
    residual_count = len(metrics)+sum(constraint_sizes(q)[0] for q in intrinsic.constraints)+internal_pairs
    internal_hard = 2*len(metrics)+sum(constraint_sizes(q)[1] for q in intrinsic.constraints)+internal_pairs
    nonincident = sum(not set(a) & set(b) for a, b in combinations(block.edges, 2))
    for i, embedding in enumerate(embeddings):
        halfspaces = sum(len(f)*(len(f)-2) for j, f in enumerate(embedding.faces) if j != embedding.outer_face)
        shape_count = halfspaces+len(block.nodes)*(len(block.nodes)-1)//2+nonincident
        if internal_hard+shape_count > MAX_SCALARS or residual_count > MAX_SCALARS:
            return S1Admission(binding, "work-refused", ("s1-intrinsic-vector-budget",), count)
        for orientation in (1, -1):
            labels.append(S1Label(i, orientation, "metadata-only" if embedding.bounded_faces_edge_fused else "unsupported-face",
                                  residual_count, internal_hard+shape_count))
    return S1Admission(binding, "metadata-admitted", ("s1-scalar-contract-only-no-starts-or-accepted-body",), count,
                       intrinsic, context, tuple(labels))


def compile_s1_admission(problem: CycleConstructionProblem, topology: CycleTopologyPlan) -> S1Admission:
    return _derive(problem, topology, _binding(problem, topology))


def audit_s1_admission(problem: CycleConstructionProblem, topology: CycleTopologyPlan, saved: S1Admission) -> None:
    """Rebind saved scalar projection/coverage; no compiler/enumerator/pose call."""
    if type(saved) is not S1Admission:
        raise ValueError("s1-typed-saved-admission-required")
    expected = _derive(problem, topology, _binding(problem, topology))
    if digest_record(saved) != digest_record(expected):
        raise ValueError("s1-saved-source-view-coverage-label-binding")
