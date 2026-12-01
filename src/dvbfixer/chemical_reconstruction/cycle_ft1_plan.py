"""Pure FT1 weak-dual/tree/edge-target projection. No radius evaluations or points."""
from __future__ import annotations

import math
from collections import deque
from itertools import combinations

from .cycle_ft1_contract import FT1DualEdge, FT1Face, FT1FamilyPlan, FT1Label, FT1Tree, TreeStatus
from .cycle_s1_intrinsic_contract import IntrinsicProblem
from .cycle_topology_graph import PlaneEnumeration
from .cycle_topology_readback import audit_enumeration


def authenticate_scalar_input(problem: IntrinsicProblem) -> None:
    """Source bytes/admission are still externally authenticated by their owners."""
    if type(problem) is not IntrinsicProblem:
        raise ValueError("ft1-authenticated-typed-scalar-input-required")
    problem.__post_init__()
    degree = [sum(a in e for e in problem.block.edges) for a in problem.block.nodes]
    rotations = math.prod(math.factorial(d-1) for d in degree)
    proof = PlaneEnumeration("plane-proof-only", rotations, rotations, len(problem.embeddings), True, problem.embeddings)
    audit_enumeration(problem.block, proof)


def _tree(problem: IntrinsicProblem, candidate: int) -> FT1Tree:
    e = problem.embeddings[candidate]

    def refuse(status: TreeStatus, reason: str, dual: tuple[FT1DualEdge, ...] = ()) -> FT1Tree:
        return FT1Tree(candidate, status, reason, dual, None, ())

    if not e.bounded_faces_edge_fused:
        return refuse("unsupported-face", "ft1-bounded-face-family")
    indices = tuple(i for i in range(len(e.faces)) if i != e.outer_face)
    if len(indices) > 14:
        return refuse("work-refused", "ft1-face-budget")
    edge_sets = {i: {frozenset((a, e.faces[i][(j+1) % len(e.faces[i])])) for j, a in enumerate(e.faces[i])}
                 for i in indices}
    dual = []
    for i, j in combinations(indices, 2):
        shared = edge_sets[i] & edge_sets[j]
        if shared:
            if len(shared) != 1:
                raise ValueError("ft1-invalid-shared-edge-proof")
            pair = tuple(sorted(next(iter(shared))))
            a, b = pair
            darts = []
            for face in (e.faces[i], e.faces[j]):
                darts.append(next((x, face[(k+1) % len(face)]) for k, x in enumerate(face)
                                  if {x, face[(k+1) % len(face)]} == {a, b}))
            if darts[0] != tuple(reversed(darts[1])):
                raise ValueError("ft1-shared-darts-not-opposite")
            dual.append(FT1DualEdge((i, j), (a, b)))
    dual_tuple = tuple(dual)
    near = {i: sorted(b if a == i else a for d in dual for a, b in (d.faces,) if i in {a, b}) for i in indices}
    root = min(indices, key=lambda i: e.faces[i])
    parents: dict[int, int | None] = {root: None}
    pending = deque([root])
    order = []
    while pending:
        a = pending.popleft()
        order.append(a)
        for b in near[a]:
            if b not in parents:
                parents[b] = a
                pending.append(b)
    if len(parents) != len(indices) or len(dual) != len(indices)-1:
        return refuse("unsupported-dual", "ft1-dual-not-a-tree", dual_tuple)
    lengths = {frozenset(m.atoms): float(m.target) for m in problem.metrics if m.kind == "bond"}
    visited: set[int] = set()
    covered: set[frozenset[int]] = set()
    faces = []
    try:
        for i in order:
            walk, parent = e.faces[i], parents[i]
            dart: tuple[int, ...] = ()
            if parent is not None:
                shared_edge = next(iter(edge_sets[i] & edge_sets[parent]))
                if set(walk) & visited != set(shared_edge):
                    return refuse("unsupported-alias", "ft1-child-prefix-alias", dual_tuple)
                dart = next((a, walk[(k+1) % len(walk)]) for k, a in enumerate(walk)
                            if frozenset((a, walk[(k+1) % len(walk)])) == shared_edge)
            targets = tuple(lengths[frozenset((a, walk[(k+1) % len(walk)]))] for k, a in enumerate(walk))
            maximum = max(targets)
            maximum_index = targets.index(maximum)
            perimeter = math.fsum(targets)
            others = math.fsum(x for k, x in enumerate(targets) if k != maximum_index)
            if not math.isfinite(perimeter) or not math.isfinite(others):
                raise OverflowError("nonfinite scalar envelope")
            faces.append(FT1Face(i, walk, targets, parent, dart, tuple(sorted(set(walk)-visited)), maximum_index,
                                 perimeter, maximum/2, perimeter, maximum < others))
            visited.update(walk)
            covered.update(edge_sets[i])
    except OverflowError:
        return refuse("work-refused", "ft1-face-scalar-envelope-overflow", dual_tuple)
    if visited != set(problem.block.nodes) or covered != {frozenset(x) for x in problem.block.edges}:
        raise ValueError("ft1-incomplete-block-face-coverage")
    status: TreeStatus = "tree-metadata-only" if all(f.target_polygon for f in faces) else "target-polygon-refused"
    return FT1Tree(candidate, status, "ft1-tree-scalars-only" if status == "tree-metadata-only"
                   else "ft1-strict-target-polygon-not-tolerance-feasibility", dual_tuple, root, tuple(faces))


def compile_ft1_plan(problem: IntrinsicProblem) -> FT1FamilyPlan:
    authenticate_scalar_input(problem)
    trees = tuple(_tree(problem, i) for i in range(len(problem.embeddings)))
    return FT1FamilyPlan(problem.digest, problem.origin_kind, trees,
                         tuple(FT1Label(t.candidate, s, t.status) for t in trees for s in (1, -1)))
