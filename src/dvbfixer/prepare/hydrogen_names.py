"""Allocate an added hydrogen name that survives fixed-column PDB serialization."""


def allocate_h_name(proposed: str, used: set[str]) -> str:
    if len(proposed) <= 4 and proposed not in used:
        used.add(proposed)
        return proposed
    for index in range(1, 1000):
        suffix = str(index)
        candidate = proposed[: 4 - len(suffix)] + suffix
        if candidate not in used:
            used.add(candidate)
            return candidate
    raise ValueError(f"exhausted unique PDB hydrogen names for {proposed}")
