"""Atom identities for canonical N/O protein–sugar attachments."""

GLYCOSYLATION_ANCHORS = {
    'ASN': 'ND2', 'NLN': 'ND2',
    'SER': 'OG', 'OLS': 'OG',
    'THR': 'OG1', 'OLT': 'OG1',
}


def anomeric_carbon(resname: str) -> str:
    """Return C2 for sialic acids (including GLYCAM codes), C1 otherwise."""
    if resname in {'SIA', 'NAN', 'ANE5', 'BNE5', 'ANE5AC', 'BNE5AC'}:
        return 'C2'
    if len(resname) == 3 and resname[1] in ('S', 's'):
        return 'C2'
    return 'C1'


def is_glycosylation_pair(
    protein_resname: str, protein_atom: str, sugar_resname: str, sugar_atom: str,
) -> bool:
    """Require both a canonical protein anchor and a sugar anomeric carbon."""
    from dvbfixer.ffutils import is_pdb_sugar_resname

    return (
        GLYCOSYLATION_ANCHORS.get(protein_resname) == protein_atom
        and is_pdb_sugar_resname(sugar_resname)
        and sugar_atom == anomeric_carbon(sugar_resname)
    )
