# ADR 0017: Select alternate locations by residue

Status: Accepted.

## Context

Independent per-atom choices can combine incompatible conformers. Residue
numbers can repeat across models, chains and occurrences.

## Decision

Python owns whole-state selection and keeps common atoms. Bind manual plans
to the source digest and exact residue identity. The GUI previews choices
and submits a workspace-scoped plan to the dedicated adapter.

## Consequences

Analysis may report unresolved choices. Apply requires a complete, current
selection and creates a separate artifact without optimizing coordinates
or changing occupancies. See [altlocs](../commands/altlocs.md).
