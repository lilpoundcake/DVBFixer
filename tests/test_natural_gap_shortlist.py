"""Curation must not relabel artificial holdouts or numbering jumps as real gaps."""
from pathlib import Path

from scripts.curate_natural_gap_shortlist import inventory


def test_complete_1fr2_has_no_native_internal_gap():
    source = Path(__file__).parent/'fixtures/regressions/1FR2.pdb'
    report = inventory(source.read_text())
    assert report['internal_gaps'] == []
    assert report['chains']['A']['observed_residues'] == 83
    assert report['chains']['B']['observed_residues'] == 131


def atom(serial, name, number, x):
    return (f'ATOM  {serial:5d}  CA  {name} A{number:4d}    '
            f'{x:8.3f}{0:8.3f}{0:8.3f}{1:6.2f}{10:6.2f}           C\n')


def test_missing_seqres_residues_have_two_observed_anchors():
    names = [(10,'ALA'),(11,'GLY'),(12,'SER'),(13,'THR'),
             (16,'VAL'),(17,'LEU'),(18,'TYR'),(19,'LYS')]
    text = 'SEQRES   1 A   10  ALA GLY SER THR GLU ASN VAL LEU TYR LYS\n'
    text += ''.join(atom(i+1,name,number,i*4) for i,(number,name) in enumerate(names))
    report = inventory(text)
    assert len(report['internal_gaps']) == 1
    gap = report['internal_gaps'][0]
    assert gap['sequence'] == 'EN'
    assert gap['length'] == 2
    assert gap['missing_source_residue_numbers_if_unambiguous'] == ['14','15']
    assert gap['SEQRES_start_1based'] == 5
    assert gap['SEQRES_stop_1based_inclusive'] == 6


def test_numbering_jump_is_not_by_itself_a_sequence_gap():
    text = 'SEQRES   1 A    2  ALA VAL\n'+atom(1,'ALA',10,0)+atom(2,'VAL',13,10)
    assert inventory(text)['internal_gaps'] == []
