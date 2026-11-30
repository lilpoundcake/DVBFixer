"""Bounded graph-only block/rotation/face proofs; no coordinates or chemistry inference."""
from __future__ import annotations

import itertools
import math
from dataclasses import dataclass
from typing import Literal

from .contracts import _tuple, digest_record

MAX_ROTATIONS = 4096
MAX_EMBEDDINGS = 256
Edge = tuple[int, int]


def graph_edges(size: int, edges: tuple[Edge, ...]) -> tuple[tuple[int, ...], ...]:
    if type(size) is not int or not 0 <= size <= 64 or type(edges) is not tuple or len(edges) > 128:
        raise ValueError("topology-graph-budget-or-shape")
    if any(type(e) is not tuple or len(e) != 2 or any(type(v) is not int for v in e)
           or not 0 <= e[0] < e[1] < size for e in edges) or edges != tuple(sorted(set(edges))):
        raise ValueError("topology-exact-normalized-edges")
    adjacent: list[list[int]] = [[] for _ in range(size)]
    for a, b in edges:
        adjacent[a].append(b)
        adjacent[b].append(a)
    return tuple(tuple(sorted(row)) for row in adjacent)


@dataclass(frozen=True)
class GraphBlock:
    nodes: tuple[int, ...]
    edges: tuple[Edge, ...]

    def __post_init__(self) -> None:
        if (type(self.nodes) is not tuple or not self.nodes or any(type(v) is not int for v in self.nodes)
                or self.nodes != tuple(sorted(set(self.nodes))) or self.nodes[0] < 0 or self.nodes[-1] >= 64):
            raise ValueError("topology-block-nodes")
        graph_edges(self.nodes[-1]+1, self.edges)
        if tuple(sorted({a for e in self.edges for a in e})) != self.nodes:
            raise ValueError("topology-block-edge-inventory")

    @property
    def cyclic(self) -> bool:
        return len(self.edges) >= len(self.nodes)


@dataclass(frozen=True)
class GraphInventory:
    components: tuple[tuple[int, ...], ...]
    blocks: tuple[GraphBlock, ...]
    bridges: tuple[Edge, ...]
    articulations: tuple[int, ...]
    node_blocks: tuple[tuple[int, ...], ...]
    edge_blocks: tuple[int, ...]
    cycle_rank: int

    def __post_init__(self) -> None:
        _tuple(self.components, tuple, "topology components", maximum=64)
        _tuple(self.blocks, GraphBlock, "topology blocks", maximum=128)
        _tuple(self.bridges, tuple, "topology bridges", maximum=128)
        _tuple(self.articulations, int, "topology articulations", maximum=64)
        _tuple(self.node_blocks, tuple, "topology node aliases", maximum=64)
        _tuple(self.edge_blocks, int, "topology edge assignment", maximum=128)
        if type(self.cycle_rank) is not int or self.cycle_rank < 0:
            raise ValueError("topology-inventory-cycle-rank")


def inventory_graph(size: int, edges: tuple[Edge, ...]) -> GraphInventory:
    adjacent = graph_edges(size, edges)
    entered: dict[int, int] = {}
    low: dict[int, int] = {}
    pending: list[Edge] = []
    blocks: list[GraphBlock] = []
    components = []

    def visit(a: int, parent: int | None, component: list[int]) -> None:
        entered[a] = low[a] = len(entered)
        component.append(a)
        for b in adjacent[a]:
            if b == parent:
                continue
            edge = min(a, b), max(a, b)
            if b not in entered:
                pending.append(edge)
                visit(b, a, component)
                low[a] = min(low[a], low[b])
                if low[b] >= entered[a]:
                    found = []
                    while True:
                        item = pending.pop()
                        found.append(item)
                        if item == edge:
                            break
                    blocks.append(GraphBlock(tuple(sorted({n for e in found for n in e})), tuple(sorted(found))))
            elif entered[b] < entered[a]:
                pending.append(edge)
                low[a] = min(low[a], entered[b])

    for a in range(size):
        if a not in entered:
            component: list[int] = []
            visit(a, None, component)
            components.append(tuple(sorted(component)))
    blocks.sort(key=lambda b: b.edges)
    memberships = tuple(tuple(i for i, b in enumerate(blocks) if a in b.nodes) for a in range(size))
    return GraphInventory(tuple(sorted(components)), tuple(blocks), tuple(sorted(b.edges[0] for b in blocks if len(b.edges) == 1)),
        tuple(a for a in range(size) if len(memberships[a]) > 1), memberships,
        tuple(next(i for i, b in enumerate(blocks) if e in b.edges) for e in edges), len(edges)-size+len(components))


def canonical_walk(walk: tuple[int, ...]) -> tuple[int, ...]:
    return min(walk[i:]+walk[:i] for i in range(len(walk)))


def _mirror(rotation: tuple[tuple[int, ...], ...]) -> tuple[tuple[int, ...], ...]:
    return tuple(canonical_walk(tuple(reversed(row))) for row in rotation)


def face_walks(block: GraphBlock, rotation: tuple[tuple[int, ...], ...]) -> tuple[tuple[int, ...], ...]:
    """Check every cyclic neighbour order, then independently walk every dart."""
    adjacent = {a: tuple(sorted(b if a == x else x for x, b in block.edges if a in {x, b})) for a in block.nodes}
    if (type(rotation) is not tuple or len(rotation) != len(block.nodes)
            or any(type(row) is not tuple or any(type(v) is not int for v in row)
                   or tuple(sorted(row)) != adjacent[a] or row != canonical_walk(row)
                   for a, row in zip(block.nodes, rotation, strict=True))):
        raise ValueError("topology-rotation-neighbour-incidence")
    orders = dict(zip(block.nodes, rotation, strict=True))
    remaining = {(a, b) for x, y in block.edges for a, b in ((x, y), (y, x))}
    faces = []
    while remaining:
        start = min(remaining)
        dart = start
        walk = []
        while True:
            if dart not in remaining:
                raise ValueError("topology-repeated-or-missing-dart")
            remaining.remove(dart)
            a, b = dart
            walk.append(a)
            order = orders[b]
            dart = b, order[(order.index(a)+1) % len(order)]
            if dart == start:
                break
        faces.append(canonical_walk(tuple(walk)))
    return tuple(sorted(faces))


def edge_fused_faces(faces: tuple[tuple[int, ...], ...], outer: int) -> bool:
    """Only a combinatorial placement-family diagnostic, never geometric convexity."""
    bounded = tuple(f for i, f in enumerate(faces) if i != outer)
    for i, first in enumerate(bounded):
        for second in bounded[i+1:]:
            common = set(first) & set(second)
            a_edges = {frozenset((a, first[(j+1) % len(first)])) for j, a in enumerate(first)}
            b_edges = {frozenset((a, second[(j+1) % len(second)])) for j, a in enumerate(second)}
            shared = a_edges & b_edges
            if common and (len(shared) != 1 or common != set(next(iter(shared)))):
                return False
    return True


@dataclass(frozen=True)
class PlaneEmbedding:
    rotation: tuple[tuple[int, ...], ...]
    faces: tuple[tuple[int, ...], ...]
    outer_face: int
    bounded_faces_edge_fused: bool
    orientation_tokens: tuple[int, ...] = (1, -1)

    def __post_init__(self) -> None:
        _tuple(self.rotation, tuple, "topology rotation rows", maximum=64)
        _tuple(self.faces, tuple, "topology facial walks", maximum=129)
        if (any(not row or len(row) > 128 or any(type(a) is not int or not 0 <= a < 64 for a in row)
                for row in (*self.rotation, *self.faces))
                or type(self.outer_face) is not int or not 0 <= self.outer_face < len(self.faces)
                or type(self.bounded_faces_edge_fused) is not bool
                or digest_record(self.orientation_tokens) != digest_record((1, -1))):
            raise ValueError("topology-embedding-shape")


def verify_embedding(block: GraphBlock, embedding: PlaneEmbedding) -> None:
    faces = face_walks(block, embedding.rotation)
    if (digest_record(embedding.faces) != digest_record(faces) or len(block.nodes)-len(block.edges)+len(faces) != 2
            or any(len(f) < 3 or len(set(f)) != len(f) for f in faces)
            or type(embedding.outer_face) is not int or not 0 <= embedding.outer_face < len(faces)
            or digest_record(embedding.orientation_tokens) != digest_record((1, -1))):
        raise ValueError("topology-plane-face-proof")
    mirrored = _mirror(embedding.rotation)
    outer = faces[embedding.outer_face]
    if (mirrored, canonical_walk(tuple(reversed(outer)))) < (embedding.rotation, outer):
        raise ValueError("topology-noncanonical-global-reversal")
    if type(embedding.bounded_faces_edge_fused) is not bool or embedding.bounded_faces_edge_fused != edge_fused_faces(faces, embedding.outer_face):
        raise ValueError("topology-face-placement-diagnostic")


@dataclass(frozen=True)
class PlaneEnumeration:
    status: Literal["plane-proof-only", "proven-nonplanar", "rotation-budget-refused", "embedding-budget-refused"]
    raw_rotation_count: int
    evaluated_rotation_count: int
    candidate_count: int
    candidate_count_complete: bool
    embeddings: tuple[PlaneEmbedding, ...]

    def __post_init__(self) -> None:
        _tuple(self.embeddings, PlaneEmbedding, "topology embedding proofs", maximum=MAX_EMBEDDINGS)
        if (self.status not in {"plane-proof-only", "proven-nonplanar", "rotation-budget-refused", "embedding-budget-refused"}
                or any(type(v) is not int or v < 0 for v in (self.raw_rotation_count, self.evaluated_rotation_count, self.candidate_count))
                or self.evaluated_rotation_count > min(self.raw_rotation_count, MAX_ROTATIONS)
                or self.candidate_count > MAX_EMBEDDINGS+1 or type(self.candidate_count_complete) is not bool):
            raise ValueError("topology-enumeration-shape")


def enumerate_plane_embeddings(block: GraphBlock) -> PlaneEnumeration:
    if not block.cyclic:
        raise ValueError("topology-plane-enumeration-needs-cyclic-block")
    # Canonical cyclic orders fix the first neighbour, not arbitrary atom labels.
    adjacent = tuple(tuple(sorted(b if a == x else x for x, b in block.edges if a in {x, b})) for a in block.nodes)
    total = math.prod(math.factorial(len(row)-1) for row in adjacent)
    if total > MAX_ROTATIONS:
        return PlaneEnumeration("rotation-budget-refused", total, 0, 0, False, ())
    alternatives = tuple(tuple((row[0], *tail) for tail in itertools.permutations(row[1:])) for row in adjacent)
    seen: set[tuple[tuple[tuple[int, ...], ...], tuple[int, ...]]] = set()
    results = []
    evaluated = 0
    for rotation in itertools.product(*alternatives):
        evaluated += 1
        faces = face_walks(block, rotation)
        if len(block.nodes)-len(block.edges)+len(faces) != 2 or any(len(f) < 3 or len(set(f)) != len(f) for f in faces):
            continue
        mirrored = _mirror(rotation)
        for outer in faces:
            key = min((rotation, outer), (mirrored, canonical_walk(tuple(reversed(outer)))))
            if key in seen:
                continue
            seen.add(key)
            if len(seen) > MAX_EMBEDDINGS:
                return PlaneEnumeration("embedding-budget-refused", total, evaluated, len(seen), False, ())
            chosen, exterior = key
            chosen_faces = face_walks(block, chosen)
            index = chosen_faces.index(exterior)
            result = PlaneEmbedding(chosen, chosen_faces, index, edge_fused_faces(chosen_faces, index))
            verify_embedding(block, result)
            results.append(result)
    results.sort(key=lambda e: (e.rotation, e.faces[e.outer_face]))
    return PlaneEnumeration("plane-proof-only" if results else "proven-nonplanar", total, evaluated, len(results), True, tuple(results))
