"""Generate a small protein + POPC control from OpenMM's bundled structures."""

import sys
from pathlib import Path
from typing import TextIO


def write_control(stream: TextIO) -> None:
    import openmm.app as app
    from openmm import Vec3
    from openmm.unit import nanometer

    from dvbfixer.ffutils.pdb_output import write_pdb

    def first_residues(filename, count):
        pdb = app.PDBFile(str(Path(app.__file__).parent / "data" / filename))
        model = app.Modeller(pdb.topology, pdb.positions)
        model.delete(list(model.topology.residues())[count:])
        return model

    protein = first_residues("test.pdb", 35)
    lipid = first_residues("POPC.pdb", 1)
    # This specific OpenMM file abbreviates POPC to POP. Never infer the
    # head group from a three-letter prefix in a user-supplied structure.
    residue = next(lipid.topology.residues())
    assert residue.name in {"POP", "POPC"} and lipid.topology.getNumAtoms() == 134
    residue.name = "POPC"
    residue.chain.id = "d"
    # Keep the independent fragments clear of one another. This control
    # tests inclusion in the energy calculation, not membrane geometry.
    xyz = lipid.positions.value_in_unit(nanometer)
    offset = max(p.x for p in protein.positions.value_in_unit(nanometer)) - min(p.x for p in xyz) + 1
    protein.add(lipid.topology, [p + Vec3(offset, 0, 0) for p in xyz] * nanometer)
    write_pdb(protein.topology, protein.positions, stream)


if __name__ == "__main__":
    write_control(sys.stdout)
