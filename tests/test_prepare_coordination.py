from pathlib import Path
from types import SimpleNamespace

import pytest

from dvbfixer.prepare.coordination import metal_links, restore_metal_links
from dvbfixer.prepare.hydrogen_names import allocate_h_name


def test_link_requires_both_observed_endpoints(tmp_path: Path):
    link = "LINK         NE2 HIS A  94                ZN    ZN A 262     1555   1555  2.00  \n"
    donor = "ATOM    732  NE2 HIS A  94      -7.528  -0.707  13.770  1.00  7.15           N  \n"
    ion = "HETATM 2041 ZN    ZN A 262      -6.788  -1.621  15.381  1.00  8.22          ZN  \n"
    path = tmp_path / "source.pdb"
    path.write_text(link + donor + ion)
    links = metal_links(path)
    output = tmp_path / "legacy.pdb"
    for modified in (donor.replace("13.770", "14.770"), donor.replace(" A  94", " a  94"), ""):
        output.write_text(modified + ion)
        restore_metal_links(output, links)
        assert output.read_text() == modified + ion
    output.write_text(donor.replace("HIS", "HID") + ion)
    restore_metal_links(output, links)
    assert output.read_text().startswith(link.replace("HIS", "HID"))


def test_generated_names_do_not_collide_after_serialization():
    used = {"HN61", "HN6A"}
    first = allocate_h_name("HN6A2", used)
    second = allocate_h_name("HN6A2", used)
    assert len({first, second, "HN61", "HN6A"}) == 4
    assert max(map(len, used)) <= 4


def test_nonbonded_zinc_rejects_an_unreported_donor():
    from scripts.chemical_reconstruction_metal import coordination

    from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source

    records = """LINK         NE2 HIS A  94                ZN    ZN A 262     1555   1555  2.00
LINK         NE2 HIS A  96                ZN    ZN A 262     1555   1555  2.10
LINK         ND1 HIS A 119                ZN    ZN A 262     1555   1555  1.91
LINK        ZN    ZN A 262                 O   HOH A 263     1555   1555  2.09
ATOM    732  NE2 HIS A  94      -7.528  -0.707  13.770  1.00  7.15           N
ATOM    753  NE2 HIS A  96      -6.001  -3.468  14.754  1.00  3.94           N
ATOM    930  ND1 HIS A 119      -8.127  -2.175  16.625  1.00  3.05           N
HETATM 2041 ZN    ZN A 262      -6.788  -1.621  15.381  1.00  8.22          ZN
HETATM 2042  O   HOH A 263      -5.366  -0.357  16.238  1.00  9.70           O
"""
    ion = SimpleNamespace(name="ZN", element="ZN", formal_charge=2)
    component = SimpleNamespace(component_id="ZN", ambiguous=False, formal_charge=2, bonds=(), atoms=[ion])
    lines, atoms = _parse_source(records.encode())
    group = [a for a in atoms if a.element == "ZN"]
    assert len(coordination(lines, atoms, group, component)) == 4
    with pytest.raises(ValueError, match="complete supported coordination shell"):
        coordination([line if not line.startswith("LINK         ND1") else "REMARK\n"
                      for line in lines], atoms, group, component)
