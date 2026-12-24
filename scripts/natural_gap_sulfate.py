"""Use the declared sulfate dianion only after verifying its complete isolated graph."""
import json
import sys
from pathlib import Path
from unittest.mock import patch

from openmm import NonbondedForce, unit
from openmm.app import ForceField, Modeller, PDBFile
from rdkit import Chem

from dvbfixer import lig_params
from dvbfixer.model.diffusion import boundary_refinement
from dvbfixer.prepare.smiles import _chemical_signature, _graph_mappings, _heavy_molecule
from scripts.free_gap_openmm_worker import main

SMILES = "[O-]S(=O)(=O)[O-]"


def sulfate_sdf(path, chain, resid, output, verbose=False):
    pdb = PDBFile(path)
    residue, = [r for r in pdb.topology.residues() if r.chain.id == chain and r.id == resid]
    if residue.name != "SO4":
        raise ValueError(f"No declared chemistry for {residue.name}")
    atoms = list(residue.atoms())
    indices = {a:i for i,a in enumerate(atoms)}
    edges = {(indices[a],indices[b]) for a,b in pdb.topology.bonds() if a in indices or b in indices}
    mol = _heavy_molecule(SMILES)
    maps = _graph_mappings(atoms,edges,mol)
    if len(atoms)!=5 or len(edges)!=4 or len(maps)!=24 or len({_chemical_signature(m,mol) for m in maps})!=1:
        raise ValueError("Sulfate graph is incompatible with the declared dianion")
    mol = Chem.RenumberAtoms(mol,[maps[0][i] for i in range(5)])
    coords = pdb.positions.value_in_unit(unit.angstrom)
    conf = Chem.Conformer(5)
    for i,atom in enumerate(atoms):
        conf.SetAtomPosition(i,tuple(coords[atom.index]))
    mol.AddConformer(conf)
    Chem.MolToMolFile(mol,str(output))
    return True


def run(root):
    pdb = PDBFile(str(root/"input.pdb"))
    def forcefield(*xml):
        ff = ForceField(*xml)
        with patch.object(lig_params,"_extract_residue_sdf",sulfate_sdf):
            generator = lig_params.build_ligand_generator(pdb.topology,pdb.positions,set(ff._templates),
                                                          strict=True,cache_dir=root/"cache",verbose=True)
        ff.registerTemplateGenerator(generator.generator)
        ions = Modeller(pdb.topology,pdb.positions)
        ions.delete([r for r in ions.topology.residues() if r.name!="SO4"])
        system = ff.createSystem(ions.topology)
        nb = next(f for f in system.getForces() if isinstance(f,NonbondedForce))
        charges = [[nb.getParticleParameters(a.index)[0].value_in_unit(unit.elementary_charge)
                    for a in r.atoms()] for r in ions.topology.residues()]
        if not charges or any(len(q)!=5 or abs(sum(q)+2)>1e-5 for q in charges):
            raise ValueError("Parameterized sulfate does not carry charge -2")
        (root/"charge-check.json").write_text(json.dumps({"smiles":SMILES,"charges":charges},indent=2))
        return ff
    with patch.object(boundary_refinement,"ForceField",forcefield):
        main(root)


if __name__ == "__main__":
    run(Path(sys.argv[1]))
