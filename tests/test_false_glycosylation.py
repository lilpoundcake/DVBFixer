"""Short protein–sugar contacts must not fabricate glycosylation."""

from pathlib import Path

import pytest

from dvbfixer.ffutils.glycosylation import is_glycosylation_pair
from dvbfixer.pdbutils import inference

SOURCE = Path(__file__).parent / 'fixtures/false_glyc/glycan_puppet.pdb'
TRUE_LINKS = {(10, 13), (21, 24), (33, 38), (44, 49), (20, 60)}
FALSE_LINK = (45, 801)


@pytest.mark.parametrize('protein,anchor', [('ASN', 'ND2'), ('NLN', 'ND2'),
                                          ('SER', 'OG'), ('THR', 'OG1')])
@pytest.mark.parametrize('sugar,atom', [('GAL', 'C1'), ('NAG', 'C1'), ('0YB', 'C1'),
                                       ('SIA', 'C2'), ('0SA', 'C2')])
def test_canonical_attachment_atoms(protein, anchor, sugar, atom):
    assert is_glycosylation_pair(protein, anchor, sugar, atom)
    assert not is_glycosylation_pair(protein, anchor, sugar, 'O3')
    assert not is_glycosylation_pair(protein, anchor, sugar, 'C1' if atom == 'C2' else 'C2')
    assert not is_glycosylation_pair('ASN', 'OD1', sugar, atom)


@pytest.mark.parametrize('backend', ['openbabel', 'fallback', 'inherited'])
def test_inference_rejects_false_contact_preserves_glycan(tmp_path, monkeypatch, backend):
    path = tmp_path / 'input.pdb'
    text = SOURCE.read_text()
    if backend == 'inherited':
        text += 'CONECT   45  801\n'
    path.write_text(text)
    if backend != 'openbabel':
        monkeypatch.setattr(inference, '_openbabel_bonds', lambda path: None)
    else:
        pytest.importorskip('openbabel.openbabel')
        assert FALSE_LINK in inference._openbabel_bonds(str(path))
    bonds = set(inference.infer_conect_records(str(path)))
    assert FALSE_LINK not in bonds
    assert TRUE_LINKS <= bonds


@pytest.mark.parametrize('explicit', [False, True])
def test_consumers_ignore_bad_conect(tmp_path, explicit):
    from dvbfixer.glycam import _detect_glycosidic_bonds, _parse_pdb
    from dvbfixer.prepare.glycan import find_glycosylated_atoms_with_sugar

    path = tmp_path / 'input.pdb'
    path.write_text(SOURCE.read_text() + ('CONECT   45  801\n' if explicit else ''))
    assert find_glycosylated_atoms_with_sugar(str(path)) == {}
    atoms, residues, graph, _ = _parse_pdb(str(path))
    assert _detect_glycosidic_bonds(atoms, residues, graph)[1] == []


@pytest.mark.parametrize("explicit", [False, True])
def test_no_infer_keeps_only_explicit_protein_sugar_links(tmp_path, explicit):
    from dvbfixer.glycam import main
    from dvbfixer.prepare.glycan import find_glycosylated_atoms_with_sugar

    path = tmp_path / "input.pdb"
    output = tmp_path / "converted.pdb"
    path.write_text(
        'ATOM      1  ND2 ASN B  96       0.000   0.000   0.000  1.00  1.00           N  \n'
        'HETATM    2  C1  GAL A   4       1.691   0.000   0.000  1.00  1.00           C  \n'
        + ('CONECT    1    2\n' if explicit else '')
    )
    main([str(path), '--no-infer-conect', '-o', str(output)])
    assert output.read_text().splitlines()[0][17:20] == ('NLN' if explicit else 'ASN')
    assert bool(find_glycosylated_atoms_with_sugar(output, infer_protein_links=False)) == explicit

    app = pytest.importorskip('openmm.app')
    from dvbfixer.acpype_export import add_glycam_bonds

    pdb = app.PDBFile(str(output))
    add_glycam_bonds(pdb.topology, app.ForceField(), positions=pdb.positions,
                     infer_protein_links=False)
    assert pdb.topology.getNumBonds() == int(explicit)


def test_true_attachment_at_same_distance(tmp_path):
    from dvbfixer.glycam import _detect_glycosidic_bonds, _parse_pdb
    from dvbfixer.prepare.glycan import find_glycosylated_atoms_with_sugar

    # Minimal positive control: unlike the real O3 contact, C1 is valid.
    path = tmp_path / 'positive.pdb'
    path.write_text(
        'ATOM      1  ND2 ASN B  96       0.000   0.000   0.000  1.00  1.00           N  \n'
        'HETATM    2  C1  GAL A   4       1.691   0.000   0.000  1.00  1.00           C  \n'
        'CONECT    1    2\n'
    )
    assert (1, 2) in inference.infer_conect_records(str(path))
    assert find_glycosylated_atoms_with_sugar(str(path)) == {('B', '96', 'ND2'): 'GAL'}
    atoms, residues, graph, _ = _parse_pdb(str(path))
    assert len(_detect_glycosidic_bonds(atoms, residues, graph)[1]) == 1
    Chem = pytest.importorskip('rdkit.Chem')
    from dvbfixer.prepare.glycan import _filter_rdkit_protein_sugar_contacts

    mol = Chem.MolFromPDBBlock(path.read_text(), sanitize=False, removeHs=False)
    assert _filter_rdkit_protein_sugar_contacts(mol).GetBondBetweenAtoms(0, 1) is not None


def test_rdkit_does_not_reintroduce_contact():
    Chem = pytest.importorskip('rdkit.Chem')
    from dvbfixer.prepare.glycan import _filter_rdkit_protein_sugar_contacts

    mol = Chem.MolFromPDBBlock(SOURCE.read_text(), sanitize=False, removeHs=False)
    indices = {a.GetPDBResidueInfo().GetSerialNumber(): a.GetIdx() for a in mol.GetAtoms()}
    # Exercise the guard even if a future RDKit version stops perceiving this pair.
    editable = Chem.RWMol(mol)
    if editable.GetBondBetweenAtoms(indices[45], indices[801]) is None:
        editable.AddBond(indices[45], indices[801], Chem.BondType.SINGLE)
    filtered = _filter_rdkit_protein_sugar_contacts(editable.GetMol())
    assert filtered.GetBondBetweenAtoms(indices[45], indices[801]) is None
    for a, b in TRUE_LINKS:
        assert filtered.GetBondBetweenAtoms(indices[a], indices[b]) is not None


def test_convert_with_inference_keeps_asn_unmodified(tmp_path):
    from dvbfixer.glycam import main

    output = tmp_path / 'converted.pdb'
    main([str(SOURCE), '-o', str(output)])
    names = {line[17:20].strip() for line in output.read_text().splitlines()
             if line.startswith(('ATOM', 'HETATM'))}
    assert 'ASN' in names
    assert 'NLN' not in names
    bonds = inference._parse_existing_conect(str(output))
    # Conversion may move reducing-end O1 into ROH and reserialize atoms.
    new_serials = {line[30:54]: int(line[6:11])
                   for line in output.read_text().splitlines()
                   if line.startswith(('ATOM', 'HETATM'))}
    mapping = {int(line[6:11]): new_serials[line[30:54]]
               for line in SOURCE.read_text().splitlines()
               if line.startswith(('ATOM', 'HETATM'))}
    def remap(pair):
        return tuple(sorted(mapping[serial] for serial in pair))
    assert remap(FALSE_LINK) not in bonds
    assert {remap(pair) for pair in TRUE_LINKS} <= bonds
