from pathlib import Path

import pytest
from scripts.reconstruct_missing_atoms import reconstruct

from dvbfixer.ffutils.dat import DatRecord
from dvbfixer.pdb_component_reconstruction import _format_generated_atom

ACT = ("ACT", Path(__file__).parent/"fixtures/chemical_reconstruction/ccd/ACT.cif",
       "84496b5575ab0672cfc921426995c80ae04968435ad9581c3b47d07ea1e0839d")


def acetate(chain, start, offset):
    observed = [("C", -.072, 0), ("O", -.682, 1.056), ("OXT", -.682, -1.056)]
    return "".join(_format_generated_atom(serial=i, name=n, element=n[0], position=(x+offset, y, 0),
                                          residue_name="ACT", chain_id=chain, sequence_number="1",
                                          insertion_code="A") for i, (n, x, y) in enumerate(observed, start))


def test_two_instances_share_ccd_and_preserve_distinct_sidecar_keys(tmp_path):
    master = "MASTER    "+"".join(f"{n:5d}" for n in (0, 0, 0, 0, 0, 0, 0, 0, 6, 1, 0, 0))
    source = acetate("a", 1, 0)+acetate("A", 4, 20)+"TER       7\n"+master+"\nEND\n"
    path = tmp_path/"input.pdb"
    path.write_text(source)
    dest = tmp_path/"run"
    assert reconstruct(path, dest, set(), [ACT])["status"] == "accepted"
    out = (dest/"accepted/output.pdb").read_text()
    assert all(line in out.splitlines() for line in source.splitlines() if not line.startswith("MASTER"))
    assert out.splitlines()[-2] == master[:50]+"    8"+master[55:60]+"    2"+master[65:]
    assert "HETATM    8" in out and "HETATM    9" in out
    assert DatRecord.load(dest/"accepted/output.dat").added_keys() == {
        ("a", "1", "A", "CH3"), ("A", "1", "A", "CH3")}
    with pytest.raises(FileExistsError):
        reconstruct(path, dest, set(), [ACT])


def test_no_partial_output_after_late_ligand_refusal(tmp_path):
    path = tmp_path/"input.pdb"
    path.write_text(acetate("A", 1, 0)+acetate("B", 4, 20).splitlines(keepends=True)[0]+"END\n")
    orig = path.read_bytes()
    dest = tmp_path/"run"
    report = reconstruct(path, dest, set(), [ACT])
    assert report["status"] == "refused"
    assert report["ligands"][0]["added"] == ["CH3"]
    assert not (dest/"accepted").exists()
    assert path.read_bytes() == orig
