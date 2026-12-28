"""Preserve Lipid17 residue names across OpenMM PDB round trips."""

from io import StringIO
from typing import Any, TextIO

from dvbfixer.residue_registry import LIPID17_RESNAMES


def write_pdb(topology: Any, positions: Any, stream: TextIO) -> None:
    """Keep OpenMM serials and IDs; use column 21 for known four-letter lipids."""
    from openmm.app import PDBFile

    if not any(r.name in LIPID17_RESNAMES for r in topology.residues()):
        PDBFile.writeFile(topology, positions, stream, keepIds=True)
        return

    # OpenMM writes one record per atom in topology order and truncates
    # residue names. POPC and POPE cannot be distinguished from "POP" alone.
    buffer = StringIO()
    PDBFile.writeFile(topology, positions, buffer, keepIds=True)
    buffer.seek(0)
    atoms = iter(topology.atoms())
    name = None
    for line in buffer:
        if line.startswith(("ATOM  ", "HETATM")):
            name = next(atoms).residue.name
        elif not line.startswith("TER   "):
            stream.write(line)
            continue
        if name in LIPID17_RESNAMES:
            if line[17:20] != name[:3]:
                raise ValueError(f"Unexpected OpenMM lipid record for {name}")
            line = line[:17] + name + line[21:]
        stream.write(line)
    if next(atoms, None) is not None:
        raise ValueError("Incomplete OpenMM PDB output")
