"""Select input waters independently of ligand retention and solvent-box setup."""

from typing import Any

WATER_NAMES = frozenset({'HOH', 'WAT', 'TIP3', 'TIP', 'SOL', 'T3P', 'T4P', 'T5P'})


def select_input_waters(modeller: Any, keep_water: bool) -> None:
    """Apply the input policy before OpenMM's internal hydrogen minimization."""
    waters = [r for r in modeller.topology.residues() if r.name.upper() in WATER_NAMES]
    if not waters:
        return
    if not keep_water:
        modeller.delete(waters)
        print(f"Removed {len(waters)} input water(s) before hydrogen placement (--keep-water to retain)")
        return

    # A manually positioned molecule may displace a crystallographic water.
    # At sub-angstrom O/heavy distances a newly placed H can land exactly
    # on the neighbour, making OpenMM's starting energy non-finite.
    from openmm.unit import nanometer
    from scipy.spatial import cKDTree

    atoms = list(modeller.topology.atoms())
    xyz = modeller.positions.value_in_unit(nanometer)
    tree = cKDTree(xyz)
    for water in waters:
        for atom in water.atoms():
            if atom.element is None:
                continue
            for index in tree.query_ball_point(xyz[atom.index], 0.1):
                other = atoms[index]
                if other.residue == water or other.element is None:
                    continue
                distance = tree.data[atom.index] - tree.data[index]
                heavy = atom.element.symbol != 'H' and other.element.symbol != 'H'
                if not heavy and distance.dot(distance) > 0.001**2:
                    continue
                res = other.residue
                raise ValueError(
                    f"Retained water {water.chain.id}/{water.name}{water.id}{water.insertionCode.strip()}"
                    f"/{atom.name} overlaps {res.chain.id}/{res.name}{res.id}{res.insertionCode.strip()}"
                    f"/{other.name} ({10 * distance.dot(distance)**0.5:.3f} Å). "
                    "Remove the overlapping water or omit --keep-water."
                )
