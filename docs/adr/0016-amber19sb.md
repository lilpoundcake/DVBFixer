# ADR 0016: Explicit GROMACS Amber19SB admission

Status: Accepted.

## Context

OpenMM XML selection, PDB atom naming and GROMACS topology construction use
different parameter and compatibility rules.

## Decision

Keep `top --ff amber` as the legacy default. `top --ff amber19sb` verifies
the pinned upstream bundle and preflights supported protein, caps, water
and simple ions before writing. Preserve CMAP and exact water/ion pairing.

## Consequences

Reject unsupported components instead of dropping chains or substituting
parameters. `atom-names` can target the corresponding dialect independently;
conversion does not certify topology compatibility. See [provenance](../provenance/amber19sb-gromacs.md).
