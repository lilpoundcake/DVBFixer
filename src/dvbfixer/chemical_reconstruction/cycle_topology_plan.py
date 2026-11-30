"""Private S0 topology/authority/boundary metadata. No embedding or coordinate API."""
from __future__ import annotations

import json
import math
from dataclasses import asdict, dataclass
from typing import Literal

from dvbfixer.domain.structure_identity import ExactAtomRef

from .contracts import ConstraintKind, _identity, _number, _sha, _tuple, digest_record
from .cycle_contract import CycleConstructionProblem
from .cycle_topology_graph import (
    MAX_EMBEDDINGS,
    MAX_ROTATIONS,
    Edge,
    GraphInventory,
    PlaneEnumeration,
    enumerate_plane_embeddings,
    graph_edges,
    inventory_graph,
    verify_embedding,
)

Bindings = tuple[str, str, str, str, str, str, str, str, str]
PlanStatus = Literal["planned-topology-only", "unqualified", "budget-refused", "proven-nonplanar"]


@dataclass(frozen=True)
class TopologyAtom:
    identity: ExactAtomRef
    element: str
    aromatic: bool
    generated: bool

    def __post_init__(self) -> None:
        _identity(self.identity)
        if type(self.element) is not str or not self.element or type(self.aromatic) is not bool or type(self.generated) is not bool:
            raise ValueError("topology-atom-chemistry-or-ownership-shape")


@dataclass(frozen=True)
class TopologyBond:
    atoms: Edge
    order: float
    aromatic: bool

    def __post_init__(self) -> None:
        if (type(self.atoms) is not tuple or len(self.atoms) != 2 or any(type(v) is not int for v in self.atoms)
                or not 0 <= self.atoms[0] < self.atoms[1] < 64 or not _number(self.order) or self.order <= 0
                or type(self.aromatic) is not bool):
            raise ValueError("topology-bond-chemistry-shape")


@dataclass(frozen=True)
class TopologyBlockPlan:
    block_index: int
    family: Literal["aromatic-plane-candidate", "explicit-planar-group-candidate", "mixed-planar-authority-unqualified", "nonplanar-embedding-family-not-qualified"]
    generated_nodes: tuple[int, ...]
    fixed_nodes: tuple[int, ...]
    attachments: tuple[Edge, ...]
    direct_fixed_neighbours: tuple[int, ...]
    planar_constraint_indices: tuple[int, ...]
    enumeration: PlaneEnumeration
    placement_notes: tuple[str, ...]

    def __post_init__(self) -> None:
        if type(self.block_index) is not int or not 0 <= self.block_index < 128:
            raise ValueError("topology-block-index")
        if type(self.enumeration) is not PlaneEnumeration:
            raise ValueError("typed-topology-enumeration-required")
        for row in (self.generated_nodes, self.fixed_nodes, self.direct_fixed_neighbours, self.planar_constraint_indices):
            if type(row) is not tuple or any(type(v) is not int or v < 0 for v in row) or row != tuple(sorted(set(row))):
                raise ValueError("topology-block-role-or-authority-indices")
        _tuple(self.attachments, tuple, "topology block attachments", maximum=128)
        _tuple(self.placement_notes, str, "topology placement diagnostics", maximum=16)


@dataclass(frozen=True)
class CycleTopologyPlan:
    problem_digest: str
    request_digest: str
    source_sha256: str
    observations_digest: str
    graph_digest: str
    state_authority_digest: str
    constraints_digest: str
    context_connections_digest: str
    policy_digest: str
    nodes: tuple[TopologyAtom, ...]
    bonds: tuple[TopologyBond, ...]
    inventory: GraphInventory
    frame_anchors: tuple[int, ...]
    generated_islands: tuple[tuple[int, ...], ...]
    graph_boundary_edges: tuple[Edge, ...]
    constraint_roles: tuple[str, ...]
    blocks: tuple[TopologyBlockPlan, ...]
    joint_candidate_count: int
    candidate_count_complete: bool
    status: Literal["planned-topology-only", "unqualified", "budget-refused", "proven-nonplanar"]
    reasons: tuple[str, ...]
    rotation_limit: int = MAX_ROTATIONS
    embedding_limit: int = MAX_EMBEDDINGS
    revision: Literal["cycle-topology-plan-v1-metadata-only"] = "cycle-topology-plan-v1-metadata-only"

    def __post_init__(self) -> None:
        for value in (self.problem_digest, self.request_digest, self.source_sha256, self.observations_digest,
                      self.graph_digest, self.state_authority_digest, self.constraints_digest, self.context_connections_digest,
                      self.policy_digest):
            _sha(value)
        _tuple(self.nodes, TopologyAtom, "topology atom inventory", maximum=64)
        _tuple(self.bonds, TopologyBond, "topology bond inventory", maximum=128)
        _tuple(self.blocks, TopologyBlockPlan, "topology cyclic blocks", maximum=128)
        if type(self.inventory) is not GraphInventory:
            raise ValueError("typed-topology-inventory-required")
        if (self.revision != "cycle-topology-plan-v1-metadata-only"
                or digest_record((self.rotation_limit, self.embedding_limit)) != digest_record((MAX_ROTATIONS, MAX_EMBEDDINGS))
                or self.status not in {"planned-topology-only", "unqualified", "budget-refused", "proven-nonplanar"}
                or type(self.joint_candidate_count) is not int or self.joint_candidate_count < 0
                or type(self.candidate_count_complete) is not bool
                or not self.reasons or self.reasons != tuple(sorted(set(self.reasons)))):
            raise ValueError("topology-plan-revision-status-or-budget")
        graph_edges(len(self.nodes), tuple(b.atoms for b in self.bonds))
        identities = tuple(a.identity for a in self.nodes)
        if identities != tuple(sorted(set(identities))) or any(type(a.aromatic) is not bool or type(a.generated) is not bool for a in self.nodes):
            raise ValueError("topology-exact-node-identity-or-role")
        # Inherited parser budgets are admission, never expanded for face output.
        from .research_decode import parse_research_json
        parse_research_json(json.dumps(asdict(self), sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False).encode())

    @property
    def digest(self) -> str:
        return digest_record(self)

    @property
    def coordinates_produced(self) -> Literal[False]:
        return False

    @property
    def embedding_ready(self) -> Literal[False]:
        return False

    @property
    def geometry_approved(self) -> Literal[False]:
        return False

    @property
    def solver_defined(self) -> Literal[False]:
        return False

    @property
    def H_parent_approved(self) -> Literal[False]:
        return False

    @property
    def source_coverage_verified(self) -> Literal[False]:
        return False

    @property
    def md_ready(self) -> Literal[False]:
        return False

    @property
    def constructor_approved(self) -> Literal[False]:
        return False

    @property
    def production_enabled(self) -> Literal[False]:
        return False


def _source_metadata(problem: CycleConstructionProblem) -> tuple[tuple[TopologyAtom, ...], tuple[TopologyBond, ...], Bindings]:
    if type(problem) is not CycleConstructionProblem:
        raise ValueError("typed-cycle-problem-required-for-topology")
    source = problem.source
    component = next(c for c in source.components if c.identity in source.targets)
    state = component.resolved
    if state is None:
        raise ValueError("topology-resolved-authority-required")
    by_name = {a.name: a for a in state.graph.atoms}
    nodes = tuple(TopologyAtom(a, by_name[a.name].element, by_name[a.name].aromatic, a in source.ownership.generated)
                  for a in problem.coverage.heavy_nodes)
    index = {a.identity: i for i, a in enumerate(nodes)}
    chemistry = {frozenset((b.atom1, b.atom2)): b for b in state.graph.bonds}
    bonds = tuple(TopologyBond((index[a], index[b]), chemistry[frozenset((a.name, b.name))].order,
                              chemistry[frozenset((a.name, b.name))].aromatic) for a, b in problem.coverage.heavy_edges)
    pins = (problem.digest, source.digest, source.source_sha256, problem.coverage.observations_digest,
        problem.coverage.graph_digest, digest_record(state), digest_record((*source.constraints, *problem.extra_constraints)),
        digest_record((source.components, source.connections, source.origin)), digest_record(problem.policy))
    return nodes, bonds, pins


def _block_metadata(problem: CycleConstructionProblem, nodes: tuple[TopologyAtom, ...], bonds: tuple[TopologyBond, ...],
                    inventory: GraphInventory, block_index: int, enumeration: PlaneEnumeration) -> TopologyBlockPlan:
    block = inventory.blocks[block_index]
    chosen = set(block.nodes)
    indices = {a.identity: i for i, a in enumerate(nodes)}
    planes = tuple(i for i, q in enumerate((*problem.source.constraints, *problem.extra_constraints))
                   if q.kind == ConstraintKind.PLANARITY and {nodes[a].identity for a in chosen} <= set(q.atoms))
    flags = [nodes[a].aromatic for a in block.nodes]+[b.aromatic for b in bonds if b.atoms in block.edges]
    family: Literal["aromatic-plane-candidate", "explicit-planar-group-candidate", "mixed-planar-authority-unqualified", "nonplanar-embedding-family-not-qualified"]
    if all(flags):
        family = "aromatic-plane-candidate"
    elif any(flags):
        family = "mixed-planar-authority-unqualified"
    elif planes:
        family = "explicit-planar-group-candidate"
    else:
        family = "nonplanar-embedding-family-not-qualified"
    attachments = tuple(sorted((a, b) if a in chosen else (b, a) for a, b in (x.atoms for x in bonds)
                               if (a in chosen) != (b in chosen)))
    generated = tuple(a for a in block.nodes if nodes[a].generated)
    fixed = tuple(a for a in block.nodes if not nodes[a].generated)
    notes = {"placement-DOFs-not-numerically-qualified"}
    if not generated:
        notes.add("fixed-only-cycle-retained")
    if any(sum(a in other.nodes and other.cyclic for other in inventory.blocks) > 1 for a in block.nodes):
        notes.add("shared-cyclic-articulation-placement-unqualified")
    if enumeration.embeddings and not any(e.bounded_faces_edge_fused for e in enumeration.embeddings):
        notes.add("bridged-or-complex-face-placement-unqualified")
    if enumeration.candidate_count > 1:
        notes.add("embedding-or-outer-face-ambiguity-retained")
    # Ensure every declared constraint index is interpreted in the exact source
    # identity namespace; no face/plane is guessed from geometry or residue name.
    if any(nodes[a].identity not in indices for a in block.nodes):
        raise ValueError("topology-block-identity-binding")
    return TopologyBlockPlan(block_index, family, generated, fixed, attachments,
        tuple(sorted({b for _, b in attachments if not nodes[b].generated})), planes, enumeration, tuple(sorted(notes)))


def _plan_status(blocks: tuple[TopologyBlockPlan, ...]) -> tuple[PlanStatus, tuple[str, ...], int, bool]:
    reasons: set[str] = set()
    if any(b.enumeration.status.endswith("budget-refused") for b in blocks):
        return "budget-refused", ("topology-enumeration-budget-refused-not-chemical-infeasibility",), 0, False
    if any(b.enumeration.status == "proven-nonplanar" for b in blocks):
        return "proven-nonplanar", ("complete-rotation-search-has-no-genus-zero-proof",), 0, True
    count = math.prod(b.enumeration.candidate_count for b in blocks)
    if count > MAX_EMBEDDINGS:
        return "budget-refused", ("topology-joint-embedding-budget-refused-not-chemical-infeasibility",), count, True
    for b in blocks:
        if not b.generated_nodes:
            continue
        if b.family.endswith("unqualified") or b.family == "nonplanar-embedding-family-not-qualified":
            reasons.add(b.family)
        reasons.update(note for note in b.placement_notes if note in {
            "shared-cyclic-articulation-placement-unqualified", "bridged-or-complex-face-placement-unqualified"})
    if reasons:
        return "unqualified", tuple(sorted(reasons)), count, True
    return "planned-topology-only", ("topology-proof-only-no-geometry-placement-or-numerics",), count, True


def compile_cycle_topology_plan(problem: CycleConstructionProblem) -> CycleTopologyPlan:
    nodes, bonds, pins = _source_metadata(problem)
    inventory = inventory_graph(len(nodes), tuple(b.atoms for b in bonds))
    blocks = tuple(_block_metadata(problem, nodes, bonds, inventory, i, enumerate_plane_embeddings(block))
                   for i, block in enumerate(inventory.blocks) if block.cyclic)
    status, reasons, count, complete = _plan_status(blocks)
    indices = {a.identity: i for i, a in enumerate(nodes)}
    return CycleTopologyPlan(*pins, nodes, bonds, inventory, tuple(indices[a] for a in problem.anchors),
        tuple(tuple(indices[a] for a in group.atoms) for group in problem.coverage.blocks),
        tuple(sorted((indices[a], indices[b]) for group in problem.coverage.blocks for a, b in group.boundary_edges)),
        problem.coverage.constraint_roles, blocks, count, complete, status, reasons)


def _components(nodes: set[int], edges: tuple[Edge, ...]) -> tuple[tuple[int, ...], ...]:
    """Independent deletion-based connectivity for saved inventory readback."""
    pending = set(nodes)
    output = []
    while pending:
        reached = set()
        stack = [min(pending)]
        while stack:
            a = stack.pop()
            if a in reached:
                continue
            reached.add(a)
            stack.extend(b if a == x else x for x, b in edges if a in {x, b} and {x, b} <= nodes)
        pending -= reached
        output.append(tuple(sorted(reached)))
    return tuple(sorted(output))


def audit_cycle_topology_plan(problem: CycleConstructionProblem, plan: CycleTopologyPlan) -> None:
    """Saved metadata readback; does not call compiler, enumeration or any solver."""
    nodes, bonds, pins = _source_metadata(problem)
    actual_pins = (plan.problem_digest, plan.request_digest, plan.source_sha256, plan.observations_digest,
        plan.graph_digest, plan.state_authority_digest, plan.constraints_digest, plan.context_connections_digest, plan.policy_digest)
    if digest_record((nodes, bonds, pins)) != digest_record((plan.nodes, plan.bonds, actual_pins)):
        raise ValueError("topology-source-authority-observation-binding")
    edges = tuple(b.atoms for b in bonds)
    inventory = plan.inventory
    complete_nodes = set(range(len(nodes)))
    components = _components(complete_nodes, edges)
    if digest_record(inventory.components) != digest_record(components) or type(inventory.cycle_rank) is not int or inventory.cycle_rank != len(edges)-len(nodes)+len(components):
        raise ValueError("topology-component-or-cycle-rank-proof")
    bridges = tuple(e for e in edges if len(_components(complete_nodes, tuple(x for x in edges if x != e))) > len(components))
    articulations = tuple(a for a in range(len(nodes)) if len(_components(complete_nodes-{a}, edges)) > len(components))
    flattened = tuple(sorted(e for b in inventory.blocks for e in b.edges))
    if digest_record(flattened) != digest_record(edges) or digest_record((bridges, articulations)) != digest_record((inventory.bridges, inventory.articulations)):
        raise ValueError("topology-edge-block-or-deletion-proof")
    if inventory.blocks != tuple(sorted(inventory.blocks, key=lambda b: b.edges)):
        raise ValueError("topology-block-order")
    if sum(len(b.edges)-len(b.nodes)+1 for b in inventory.blocks) != inventory.cycle_rank:
        raise ValueError("topology-block-cycle-rank-additivity")
    # A valid block-cut incidence structure is a forest, even when every original
    # ring vertex is also a real articulation through some external bridge.
    parent = list(range(len(nodes)+len(inventory.blocks)))
    def find(a: int) -> int:
        while parent[a] != a:
            a = parent[a]
        return a
    for i, block in enumerate(inventory.blocks):
        for a in block.nodes:
            left, right = find(a), find(len(nodes)+i)
            if left == right:
                raise ValueError("topology-nonmaximal-block-cut-cycle")
            parent[left] = right
    for block in inventory.blocks:
        if block.nodes != tuple(sorted({a for e in block.edges for a in e})) or len(_components(set(block.nodes), block.edges)) != 1:
            raise ValueError("topology-block-node-coverage")
        if any(len(_components(set(block.nodes)-{a}, block.edges)) > 1 for a in block.nodes):
            raise ValueError("topology-block-not-biconnected")
    memberships = tuple(tuple(i for i, b in enumerate(inventory.blocks) if a in b.nodes) for a in range(len(nodes)))
    assignment = tuple(next(i for i, b in enumerate(inventory.blocks) if e in b.edges) for e in edges)
    if digest_record((memberships, assignment, tuple(a for a, row in enumerate(memberships) if len(row) > 1))) != digest_record((inventory.node_blocks, inventory.edge_blocks, articulations)):
        raise ValueError("topology-shared-atom-alias-or-maximal-block-proof")
    expected_blocks = tuple(i for i, b in enumerate(inventory.blocks) if b.cyclic)
    if tuple(b.block_index for b in plan.blocks) != expected_blocks:
        raise ValueError("topology-missing-cyclic-block")
    for b in plan.blocks:
        block = inventory.blocks[b.block_index]
        e = b.enumeration
        degree = [sum(a in edge for edge in block.edges) for a in block.nodes]
        if e.raw_rotation_count != math.prod(math.factorial(d-1) for d in degree):
            raise ValueError("topology-rotation-counter-binding")
        for embedding in e.embeddings:
            verify_embedding(block, embedding)
        expected = _block_metadata(problem, nodes, bonds, inventory, b.block_index, e)
        if digest_record(b) != digest_record(expected):
            raise ValueError("topology-block-chemistry-boundary-binding")
    # Exhaustiveness/status/counter proofs require deterministic graph-only replay,
    # not enumeration trust. Import the separate audit owner locally.
    from .cycle_topology_readback import audit_enumeration
    for b in plan.blocks:
        audit_enumeration(inventory.blocks[b.block_index], b.enumeration)
    status, reasons, count, complete = _plan_status(plan.blocks)
    if digest_record((status, reasons, count, complete)) != digest_record((plan.status, plan.reasons, plan.joint_candidate_count, plan.candidate_count_complete)):
        raise ValueError("topology-plan-status-counter-binding")
    indices = {a.identity: i for i, a in enumerate(nodes)}
    anchors = tuple(indices[a] for a in problem.anchors)
    islands = tuple(tuple(indices[a] for a in group.atoms) for group in problem.coverage.blocks)
    boundaries = tuple(sorted((indices[a], indices[b]) for group in problem.coverage.blocks for a, b in group.boundary_edges))
    if digest_record((anchors, islands, boundaries, problem.coverage.constraint_roles)) != digest_record((plan.frame_anchors, plan.generated_islands, plan.graph_boundary_edges, plan.constraint_roles)):
        raise ValueError("topology-frame-island-boundary-role-binding")
