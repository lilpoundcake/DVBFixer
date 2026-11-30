"""Independent exhaustive metadata enumeration readback, never numerical geometry."""
from __future__ import annotations

import itertools
import math
from collections.abc import Iterator

from .contracts import digest_record
from .cycle_topology_graph import (
    MAX_EMBEDDINGS,
    MAX_ROTATIONS,
    GraphBlock,
    PlaneEnumeration,
    canonical_walk,
    face_walks,
    verify_embedding,
)


def audit_enumeration(block: GraphBlock, result: PlaneEnumeration) -> None:
    adjacent = {a: tuple(sorted(b if a == x else x for x, b in block.edges if a in {x, b})) for a in block.nodes}
    total = math.prod(math.factorial(len(row)-1) for row in adjacent.values())
    observed = (result.status, result.raw_rotation_count, result.evaluated_rotation_count,
                result.candidate_count, result.candidate_count_complete)
    if total > MAX_ROTATIONS:
        if digest_record(observed) != digest_record(("rotation-budget-refused", total, 0, 0, False)) or result.embeddings:
            raise ValueError("topology-saved-rotation-budget-proof")
        return

    def orders(prefix: tuple[tuple[int, ...], ...]) -> Iterator[tuple[tuple[int, ...], ...]]:
        if len(prefix) == len(block.nodes):
            yield prefix
            return
        row = adjacent[block.nodes[len(prefix)]]
        for suffix in itertools.permutations(row[1:]):
            yield from orders((*prefix, (row[0], *suffix)))

    expected: set[tuple[tuple[tuple[int, ...], ...], tuple[int, ...]]] = set()
    evaluated = 0
    budget = False
    for rotation in orders(()):
        evaluated += 1
        faces = face_walks(block, rotation)
        if len(faces) != len(block.edges)-len(block.nodes)+2 or any(len(set(f)) != len(f) or len(f) < 3 for f in faces):
            continue
        inverse = tuple(canonical_walk(tuple(reversed(row))) for row in rotation)
        for face in faces:
            opposite = canonical_walk(tuple(reversed(face)))
            expected.add(min((rotation, face), (inverse, opposite)))
            if len(expected) > MAX_EMBEDDINGS:
                budget = True
                break
        if budget:
            break
    status = "embedding-budget-refused" if budget else "plane-proof-only" if expected else "proven-nonplanar"
    if digest_record(observed) != digest_record((status, total, evaluated, len(expected), not budget)):
        raise ValueError("topology-saved-exhaustiveness-counter-status")
    if budget:
        if result.embeddings:
            raise ValueError("topology-budget-has-truncated-usable-candidates")
        return
    actual = []
    for embedding in result.embeddings:
        verify_embedding(block, embedding)
        actual.append((embedding.rotation, embedding.faces[embedding.outer_face]))
    if digest_record(tuple(actual)) != digest_record(tuple(sorted(expected))):
        raise ValueError("topology-saved-missing-duplicate-or-reordered-candidate")
