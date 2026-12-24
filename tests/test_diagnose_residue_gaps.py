from io import StringIO

from pdbfixer import PDBFixer

from dvbfixer.diagnose.report import Severity
from dvbfixer.diagnose.structural import check_missing_residues, check_seqres_vs_atom


def test_missing_residue_locations_use_observed_flanks(tmp_path):
    # One chain with all three gap positions. LEU has an insertion code;
    # neither its number nor its position in the file is a SEQRES index.
    text = (
        "SEQRES   1 a    6  MET GLY LEU ASN SER TYR\n"
        "ATOM      1  CA  GLY a  40       0.000   0.000   0.000  1.00 10.00           C\n"
        "ATOM      2  CA  LEU a  40A      3.800   0.000   0.000  1.00 10.00           C\n"
        "ATOM      3  CA  SER a  42       9.000   0.000   0.000  1.00 10.00           C\n"
        "END\n"
    )
    fixer = PDBFixer(pdbfile=StringIO(text))
    fixer.findMissingResidues()
    findings = check_missing_residues(fixer)
    assert [(f.severity, f.chain, f.message.split(":")[0]) for f in findings] == [
        (Severity.ERROR, "a", "N-terminal gap before GLY 40"),
        (Severity.ERROR, "a", "internal gap between LEU 40A and SER 42"),
        (Severity.ERROR, "a", "C-terminal gap after SER 42"),
    ]
    path = tmp_path / "mixed.pdb"
    path.write_text(text)
    count, = check_seqres_vs_atom(path)
    assert "difference: 3" in count.message
    assert "terminal" not in count.message
