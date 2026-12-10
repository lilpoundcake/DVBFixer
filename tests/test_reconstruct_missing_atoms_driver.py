from pathlib import Path

import pytest
from scripts.chemical_reconstruction_all20_controls import authority_for
from scripts.chemical_reconstruction_carboxylate_state import carboxylate_parent
from scripts.reconstruct_missing_atoms import reconstruct

from dvbfixer.domain.structure_identity import ComponentInstanceRef
from dvbfixer.ffutils.dat import DatRecord
from dvbfixer.pdb_component_reconstruction import _format_generated_atom

ACT = ("ACT", Path(__file__).parent/"fixtures/chemical_reconstruction/ccd/ACT.cif",
       "84496b5575ab0672cfc921426995c80ae04968435ad9581c3b47d07ea1e0839d")

PGB = Path(__file__).parent/"fixtures/protein_context/ncac_followup/1PGB.pdb"


@pytest.mark.parametrize("number,residue,tip", [(11, "THR", "OG1"), (21, "VAL", "CG1")])
def test_distal_branches_search_fixed_cb_grid(tmp_path, number, residue, tip):
    rows = PGB.read_text().splitlines(True)
    tips = {tip, "CG2"}
    keep = [r for r in rows if not (
        r.startswith("ATOM  ") and r[17:20] == residue and r[21] == "A"
        and int(r[22:26]) == number and r[12:16].strip() in tips
    )]
    assert len(keep) == len(rows) - 2
    path = tmp_path / "input.pdb"
    path.write_text("".join(keep))
    run = tmp_path / "run"
    report = reconstruct(path, run, {residue}, sidechain_only=True)
    assert report["status"] == "accepted", report
    site, = report["sites"]
    assert site["fixed_cb_grid"]["attempted"] == 3
    assert site["fixed_cb_grid"]["selected"] is not None
    out = run / "accepted/output.pdb"
    assert {r for r in keep if r.startswith(("ATOM  ", "HETATM"))} <= set(out.read_text().splitlines(True))
    assert DatRecord.load(out.with_suffix(".dat")).added_keys() == {("A", str(number), "", n) for n in tips}


@pytest.mark.parametrize("h_name,x_shift", [("H", 0), ("HG1", 0), ("HG1", 6)])
def test_observed_h_at_damaged_thr(tmp_path, h_name, x_shift):
    # Frozen synthetic H positions from Modeller on the complete fixture.
    x, y, z = {"H": (1.840, 13.527, 5.293), "HG1": (-1.295, 15.744, 3.111)}[h_name]
    x += x_shift
    hydrogen = (f"ATOM   9000 {h_name:4s} THR A  11    {x:8.3f}{y:8.3f}{z:8.3f}"
                "  1.00  0.00           H  \n")
    rows = []
    for line in PGB.read_text().splitlines(True):
        if line.startswith("ATOM") and line[17:26] == "THR A  11":
            if line[12:16].strip() == "OG1":
                rows.append(hydrogen)
                continue
            if line[12:16].strip() == "CG2":
                continue
        rows.append(line)
    source = tmp_path / "input.pdb"
    source.write_text("".join(rows))
    run = tmp_path / "run"
    result = reconstruct(source, run, {"THR"}, sidechain_only=True)
    if not x_shift:
        assert result["status"] == "accepted", result
        out = run / "accepted/output.pdb"
        assert hydrogen in out.read_text().splitlines(True)
        assert DatRecord.load(out.with_suffix(".dat")).added_keys() == {
            ("A", "11", "", n) for n in ("OG1", "CG2")
        }
    else:
        assert "observed hydroxyl H" in result["reason"]
        assert not (run / "accepted").exists()


def test_palmitate_local_tip_requires_context_support():
    from scripts.chemical_reconstruction_ligand_file import repair_ligands

    from dvbfixer.ccd import load_ccd_component

    fixtures = PGB.parents[2]
    component = load_ccd_component(fixtures / "chemical_reconstruction/ccd_local_tip/PLM.cif", "PLM",
                                   expected_sha256="bec89dd47ade310efa953668fc7263ce50f8af133544a39f4abc824d113a720e")
    original = (fixtures / "lipid/7x35_r_u.pdb").read_bytes()
    # Hold out the methyl and its incident edges; do not supply its position.
    masked = b"".join(l for l in original.splitlines(True) if not (
        l.startswith(b"HETATM") and l[12:16].strip() == b"CG" and l[17:20] == b"PLM"
        or l.startswith(b"CONECT") and b" 5932" in l
    ))
    decisions = []
    out, dat = repair_ligands(masked, {"PLM": component}, decisions, local=True)
    assert dat.added_keys() == {("A", "301", "", "CG")}
    assert decisions[0]["findings"] == ["local-alkyl-tip"]
    added, = [l for l in out.splitlines() if l.startswith(b"HETATM") and l[12:16].strip() == b"CG"]
    import math

    point = tuple(float(added[i:i+8]) for i in (30, 38, 46))
    truth, = [l for l in original.splitlines() if l.startswith(b"HETATM") and l[12:16].strip() == b"CG"]
    assert math.dist(point, [float(truth[i:i+8]) for i in (30, 38, 46)]) < .3
    # A fixed water at the proposed site rules it out; do not choose a
    # different methyl conformer just to publish.
    blocker = b"HETATM 9999  O   HOH X   1    " + added[30:54] + b"  1.00 20.00           O\n"
    with pytest.raises(ValueError, match="does not independently favor"):
        repair_ligands(blocker + masked, {"PLM": component}, [], local=True)


@pytest.mark.parametrize("number,mask", [(15,{a}) for a in ("N","CA","C","O")] +
                         [(15,{"C","O"}), (15,{"O","OE1"}), (15,{"N","CA","C","O"}),
                          (56,{"OXT"}), (15,None)])
def test_private_backbone_file_readback(tmp_path, number, mask):
    rows = PGB.read_text().splitlines(keepends=True)
    removed = [r for r in rows if r.startswith("ATOM  ") and int(r[22:26]) == number and
               (mask is None or r[12:16].strip() in mask)]
    keep = [r for r in rows if r not in removed]
    path = tmp_path/"input.pdb"
    path.write_text("".join(keep))
    run = tmp_path/"run"
    report = reconstruct(path, run, set(), single_gaps=mask is None)
    assert report["status"] == "accepted", report
    expected = {("A",str(number),"",r[12:16].strip()) for r in removed}
    out = run/"accepted/output.pdb"
    assert expected == DatRecord.load(out.with_suffix(".dat")).added_keys()
    assert set(r for r in keep if r.startswith(("ATOM  ","HETATM"))) <= set(out.read_text().splitlines(True))


def test_gap_refuses_explicit_ter(tmp_path):
    rows = PGB.read_text().splitlines(True)
    path = tmp_path/"input.pdb"
    path.write_text("".join("TER\n" if r.startswith("ATOM  ") and r[22:26].strip()=="15" and
                            r[12:16].strip()=="N" else "" if r.startswith("ATOM  ") and
                            r[22:26].strip()=="15" else r for r in rows))
    run = tmp_path/"run"
    report = reconstruct(path, run, set(), single_gaps=True)
    assert report["status"] == "refused" and not (run/"accepted").exists()


def test_1tim_terminal_observation_warning_is_separate_from_candidate_clash():
    from dataclasses import replace

    import numpy as np
    from scripts.chemical_reconstruction_backbone_file import terminal_oxygen

    from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source

    _, atoms = _parse_source((PGB.parent.parent / "1TIM.pdb").read_bytes())
    def terminal(chain):
        return [a for a in atoms if a.chain_id == chain and a.sequence_number == "248"]

    details = {}
    group = terminal("A")
    terminal_oxygen(group, atoms, details)
    assert "1.378" in details["anchor_warning"]
    group_b = terminal("B")
    search = {}
    point = terminal_oxygen(group_b, atoms, search)
    assert search["method"] == "terminal-planar-angle-search"
    cd2 = next(a for a in group_b if a.name == "CD2")
    assert np.linalg.norm(np.array(point) - cd2.position) >= 2.32
    blocker = replace(cd2, name="TEST", position=point)
    with pytest.raises(ValueError, match=r"search exhausted; best limiting contact B/HIS248/TEST:"):
        terminal_oxygen(group_b, [*atoms, blocker])
    c, o = (np.array(next(a.position for a in group if a.name == n)) for n in ("C", "O"))
    stretched = tuple(c + 1.50 * (o - c) / np.linalg.norm(o - c))
    with pytest.raises(ValueError, match="invalid terminal carboxylate anchors"):
        terminal_oxygen([replace(a, position=stretched) if a.name == "O" else a for a in group], atoms)


@pytest.mark.parametrize("component", ["MSE", "XMT"])
def test_standardize_mse_preserves_frame(tmp_path,component):
    rows = []
    if component=="XMT":
        rows.append("MODRES 1PGB XMT A    1  MET  CONTROL\n")
    for r in PGB.read_text().splitlines(True):
        if r.startswith("ATOM  ") and r[17:20] == "MET":
            r = "HETATM"+r[6:17]+component+r[20:]
            if r[12:16].strip() == "SD":
                r = r[:12]+"SE  "+r[16:76]+"SE"+r[78:]
        elif r.startswith(("SEQRES","SHEET")):
            r = r.replace("MET",component)
        rows.append(r)
    path = tmp_path/"input.pdb"
    path.write_text("".join(rows))
    run = tmp_path/"run"
    report = reconstruct(path, run, set(), standardize=True, sidechain_only=True)
    assert report["status"] == "accepted", report
    out = (run/"accepted/output.pdb").read_text()
    assert component not in out
    for r in PGB.read_text().splitlines():
        if r.startswith("ATOM  ") and r[17:20]=="MET" and r[12:16].strip() in {"N","CA","C","O"}:
            assert r in out


@pytest.mark.parametrize("water,expected", [(True,62), (False,0)])
def test_strip_heterogens_and_water(tmp_path, water, expected):
    source = PGB.parent.parent/"independent_followup/1CTF.pdb"
    run = tmp_path/"run"
    report = reconstruct(source, run, set(), strip_heterogens=True, keep_water=water)
    assert report["status"] == "accepted", report
    kept = [r for r in (run/"accepted/output.pdb").read_text().splitlines() if r.startswith("HETATM")]
    assert len(kept) == expected and all(r[17:20]=="HOH" for r in kept)


def test_conflicting_modres_refuses_before_substitution(tmp_path):
    source = tmp_path / "input.pdb"
    records = "MODRES 1PGB MET A    1  MET  CONTROL\nMODRES 1PGB MET A    1  ALA  CONTROL\n"
    source.write_text(records + PGB.read_text())
    directory = tmp_path / "run"
    report = reconstruct(source, directory, set(), standardize=True)
    assert report["status"] == "refused" and "conflicting MODRES" in report["reason"]
    assert not (directory / "accepted").exists()


def test_substitution_updates_sequence_and_preserves_frame(tmp_path):
    run = tmp_path/"run"
    report = reconstruct(PGB, run, set(), mutations=["A:15:LYS"])
    assert report["status"] == "accepted", report
    rows = (run/"accepted/output.pdb").read_text().splitlines()
    assert [n for r in rows if r.startswith("SEQRES") for n in r[19:].split()][14]=="LYS"
    for r in PGB.read_text().splitlines():
        if r.startswith("ATOM  ") and r[17:26]=="GLU A  15" and r[12:16].strip() in {"N","CA","C","O","CB"}:
            assert r.replace("GLU","LYS") in rows


def test_substitution_retains_link_to_preserved_backbone(tmp_path):
    source = tmp_path / "input.pdb"
    link = "LINK         C   GLY A  14                 N   GLU A  15     1555   1555  1.33\n"
    source.write_text(link + PGB.read_text())
    directory = tmp_path / "run"
    report = reconstruct(source, directory, set(), mutations=["A:15:LYS"], sidechain_only=True)
    assert report["status"] == "accepted", report
    assert link.replace("GLU", "LYS") in (directory / "accepted/output.pdb").read_text()


def test_intentional_deletion_not_filled_by_single_gaps(tmp_path):
    dest = tmp_path/"run"
    report = reconstruct(PGB,dest,set(),mutations=["A:15:del"],single_gaps=True)
    assert report["status"]=="accepted",report
    assert report["single_gaps"][0]["status"]=="retained-intentional-deletion"
    record = DatRecord.load(dest/"accepted/output.dat")
    assert record.removed_residues[0]["resid"]=="15" and not record.added_atoms


def test_inspect_distinguishes_terminal_overhang_from_internal_gap():
    from scripts.chemical_reconstruction_inspect import inspect

    source = b"".join(l for l in PGB.read_bytes().splitlines(True) if not (
        l.startswith(b"ATOM  ") and l[22:26].strip() in {b"15",b"56"}))
    result = inspect(source)
    assert [(g["kind"],g["seqres_from"],g["seqres_to"]) for g in result["missing_residues"]] == [
        ("internal",15,15),("C-terminal",56,56)]
    assert not result["missing_terminals"]


def test_fragment_end_refusal_names_missing_suffix_without_assuming_free_chemistry():
    from scripts.chemical_reconstruction_inspect import inspect

    path = PGB.parents[1] / "independent_followup/1R69.pdb"
    report = inspect(path.read_bytes())
    assert report["fragment_ends"] == [{"site": "A:63", "residue": "THR", "missing_suffix": 6}]
    assert not report["missing_terminals"]

    from scripts.chemical_reconstruction_backbone_file import free_ends

    from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source

    lines, atoms = _parse_source(path.read_bytes())
    decisions = []
    selected = list(free_ends(lines, atoms, fragments=decisions, observed_fragments=True))
    assert [(r.chain_id, r.sequence_number, name) for r, name in selected] == [("A", "63", "THR")]
    assert decisions == report["fragment_ends"]


def test_state_inventory_reports_occupancy_behind_alternate_conformers():
    from scripts.chemical_reconstruction_inspect import state_choices

    choices = state_choices(PGB.with_name("1BPI.pdb").read_bytes())
    assert choices["conditional_projection"] == "occupancy"
    assert len(choices["alternate_sites"]) == 3
    assert choices["partial_components"] == ["A:59::PO4"]


def test_terminal_h1_reader_alias_must_match_observed_position():
    from dataclasses import replace

    from openmm.app import PDBFile
    from scripts.chemical_reconstruction_whole_h import _bind_input_names

    from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source

    path = PGB.parents[1] / "scoring_followup/1BTA.pdb"
    pdb = PDBFile(str(path))
    atoms = _parse_source(path.read_bytes())[1]
    original = {(a.chain_id, a.sequence_number, a.insertion_code, a.name): a for a in atoms}
    fixed, aliases = _bind_input_names(pdb, original)
    source, canonical = ("A", "1", "", "H1"), ("A", "1", "", "H")
    assert aliases == {source: canonical}
    assert fixed[canonical] is original[source]
    original[source] = replace(original[source], position=(0., 0., 0.))
    with pytest.raises(ValueError, match="OpenMM input naming"):
        _bind_input_names(pdb, original)


def test_sulfate_added_bonds_and_fixed_water_refusal():
    from scripts.chemical_reconstruction_sulfate_system import repair_sulfate_oxygen

    from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
    from dvbfixer.pdb_component_reconstruction import _component_ref

    source = (PGB.parent.parent/"independent_followup/1CTF.pdb").read_bytes()
    for oxygen in ("O1","O3"):
        rows = [r for r in source.splitlines(True) if not r.startswith(b"CONECT") and not (
            r.startswith(b"HETATM") and r[17:20]==b"SO4" and r[12:16].decode().strip()==oxygen)]
        raw = b"".join(rows)
        group = [a for a in _parse_source(raw)[1] if a.residue_name=="SO4"]
        identity = _component_ref(group[0])
        output,entry = repair_sulfate_oxygen(raw,identity)
        assert entry["atom"]==oxygen and sum(l.startswith(b"CONECT") for l in output.splitlines())==4
        if oxygen=="O3":
            import math

            atoms = _parse_source(output)[1]
            o = next(a for a in atoms if a.residue_name=="SO4" and a.name=="O3")
            water = next(a for a in atoms if a.sequence_number=="131" and a.residue_name=="HOH")
            assert math.dist(o.position,water.position)>2.14
            blocked = _format_generated_atom(serial=9876,name="O",element="O",position=o.position,
                                             residue_name="HOH",chain_id="X",sequence_number="3",insertion_code="")
            with pytest.raises(ValueError,match="clashes with retained context"):
                repair_sulfate_oxygen(blocked.encode()+raw,identity)


def test_disulfide_site_and_partner_survive_readback(tmp_path):
    from scripts.chemical_reconstruction_geometry_comparison import topology

    original = PGB.parent.parent/"scoring_followup/1CRN.pdb"
    path = tmp_path/"input.pdb"
    path.write_text("".join(l for l in original.read_text().splitlines(True) if
        not (l.startswith("ATOM  ") and l[12:16].strip()=="SG" and l[17:26]=="CYS A   3")))
    dest = tmp_path/"ss"
    report = reconstruct(path,dest,{"CYS"},clean_conect=True,sidechain_only=True)
    assert report["status"]=="accepted",report
    assert report["sites"][0]["method"]=="declared-disulfide-torsion"
    k = ("A","3","","SG")
    assert ("A","40","","SG") in topology(str(dest/"accepted/output.pdb"))[2][k]
    assert DatRecord.load(dest/"accepted/output.dat").added_keys()=={k}


def test_ligand_hydrogens_preserve_ccd_state_and_source_lines(tmp_path):
    from scripts.chemical_reconstruction_ligand_system import materialize_instance

    from dvbfixer.ccd import ccd_to_all_atom_graph, load_ccd_component
    from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
    from dvbfixer.pdb_component_reconstruction import _component_ref

    path = tmp_path/"act.pdb"
    path.write_text(acetate("a",1,0)+"END\n")
    dest = tmp_path/"heavy"
    assert reconstruct(path,dest,set(),[ACT])["status"]=="accepted"
    heavy = (dest/"accepted/output.pdb").read_bytes()
    _, atoms = _parse_source(heavy)
    graph = ccd_to_all_atom_graph(load_ccd_component(ACT[1],"ACT",expected_sha256=ACT[2]))
    full, entries, points = materialize_instance(heavy,graph,_component_ref(atoms[0]))
    assert {e["atom"] for e in entries}=={"H1","H2","H3"} and len(points)==7
    assert set(heavy.splitlines(True)) <= set(full.splitlines(True))


def test_sidechain_singleton_uses_fixed_neighbours_without_publishing_h(tmp_path):
    source = Path(__file__).parent/"fixtures/protein_context/1UBQ.pdb"
    lines = source.read_text().splitlines(keepends=True)
    held = next(line for line in lines if line.startswith("ATOM  ") and line[17:20] == "ASN"
                and line[12:16].strip() == "CG")
    damaged = tmp_path/"input.pdb"
    damaged.write_text("".join(line for line in lines if line != held))
    run = tmp_path/"run"
    report = reconstruct(damaged, run, {"ASN"}, sidechain_only=True)
    assert report["status"] == "accepted"
    assert report["sites"][0]["method"] == "local-singleton"
    assert DatRecord.load(run/"accepted/output.dat").added_keys() == {("A", held[22:26].strip(), "", "CG")}


def test_sulfate_parameters_do_not_admit_missing_sulfate_atoms(tmp_path):
    source = tmp_path/"incomplete.pdb"
    source.write_text(_format_generated_atom(serial=1, name="S", element="S", position=(0., 0., 0.),
                                             residue_name="SO4", chain_id="B", sequence_number="301",
                                             insertion_code="")+"END\n")
    destination = tmp_path/"run"
    report = reconstruct(source, destination, set(), whole_protein_ph=7, parametrize_sulfate=True)
    assert report["status"] == "refused" and "exact five atoms" in report["reason"]
    assert not (destination/"accepted").exists()
    assert not (destination/"parameterization").exists()


def test_whole_protein_keeps_ligand_repair_private_on_protonation_refusal(tmp_path):
    source = tmp_path/"input.pdb"
    source.write_text(acetate("a", 1, 0)+"END\n")
    directory = tmp_path/"run"
    result = reconstruct(source, directory, set(), [ACT], whole_protein_ph=7)
    assert result["status"] == "refused"
    assert "ligand parameterization" in result["reason"]
    assert (directory/"heavy-stage/checkpoint/output.dat").is_file()
    assert not (directory/"accepted").exists()


def acetate(chain, start, offset):
    observed = [("C", -.072, 0), ("O", -.682, 1.056), ("OXT", -.682, -1.056)]
    return "".join(_format_generated_atom(serial=i, name=n, element=n[0], position=(x+offset, y, 0),
                                          residue_name="ACT", chain_id=chain, sequence_number="1",
                                          insertion_code="A") for i, (n, x, y) in enumerate(observed, start))


def test_legacy_inventory_does_not_pool_ligand_instances(tmp_path, capsys):
    from dvbfixer.prepare.ligand_inventory import load_inventory_authorities, report_inventory

    source = tmp_path / "input.pdb"
    source.write_text(acetate("a", 1, 0) + acetate("A", 4, 20) + "END\n")
    output = tmp_path / "prepared.pdb"
    methyl = _format_generated_atom(serial=7, name="CH3", element="C", position=(1, 0, 0),
                                    residue_name="ACT", chain_id="a", sequence_number="1", insertion_code="A")
    output.write_text(acetate("a", 1, 0) + methyl + acetate("A", 4, 20) + "END\n")
    report_inventory(output, *load_inventory_authorities(source, [ACT]))
    log = capsys.readouterr().out
    assert "a/ACT1A: all 4 named CCD heavy atoms present" in log
    assert "A/ACT1A: heavy inventory differs from CCD: missing=['CH3']" in log
    output.write_text(source.read_text().replace("END\n", methyl + "END\n"))
    report_inventory(output, *load_inventory_authorities(source, [ACT]))
    assert "a/ACT1A: ambiguous atom identity" in capsys.readouterr().out


def test_observed_chloride_rejects_partial_and_external_links():
    from dataclasses import replace

    from scripts.chemical_reconstruction_ligand_file import retained_chloride

    from dvbfixer.ccd import load_ccd_component
    from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source

    component = load_ccd_component(ACT[1], "ACT")
    chloride = replace(component.atoms[0], name="CL", element="CL", formal_charge=-1)
    component = replace(component, component_id="CL", atoms=(chloride,), bonds=(), formal_charge=-1)
    line = "HETATM 9999 CL    CL X   1      60.000  60.000  60.000  1.00 20.00          CL1-\n"
    for source, error in [(line, None), (line.replace("1.00 20.", "0.50 20."), "full-occupancy"),
                          (line + acetate("A", 1, 0) + "CONECT    1 9999\n", "linked chloride")]:
        lines, atoms = _parse_source((source+"END\n").encode())
        if error is None:
            retained_chloride(lines, atoms, atoms[:1], component)
        else:
            with pytest.raises(ValueError, match=error):
                retained_chloride(lines, atoms, atoms[:1], component)
            if error == "full-occupancy":
                retained_chloride(lines, atoms, atoms[:1], component, occupied=True)


def test_internal_methylene_uses_both_unchanged_flanks():
    import math

    from scripts.chemical_reconstruction_ligand_file import repair_ligands

    from dvbfixer.ccd import load_ccd_component
    from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source

    fixtures = PGB.parents[2]
    ccd = load_ccd_component(fixtures/"chemical_reconstruction/ccd_local_tip/PLM.cif","PLM")
    raw = (fixtures/"lipid/7x35_r_u.pdb").read_bytes()
    masked = b"".join(l for l in raw.splitlines(True) if not (
        l.startswith(b"HETATM") and l[6:11]==b" 5931" or l.startswith(b"CONECT") and b" 5931" in l))
    decisions = []
    out, dat = repair_ligands(masked, {"PLM":ccd}, decisions, local=True)
    assert dat.added_keys() == {("A","301","","CF")}
    assert decisions[0]["findings"]==["local-alkyl-bridge"]
    coords = {a.name:a.position for a in _parse_source(out)[1] if a.residue_name=="PLM"}
    for flank in ("CE","CG"):
        assert 1.50 < math.dist(coords["CF"],coords[flank]) < 1.56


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


def test_inherited_ownership_is_fixed_and_distinct_from_current_additions(tmp_path):
    source = tmp_path/"input.pdb"
    source.write_text(acetate("a", 1, 0)+acetate("A", 4, 20)+"END\n")
    upstream = DatRecord(
        added_atoms=[dict(chain="a", resid="1", icode="A", resname="ACT", atom="O", element="O")],
        target_chains={"a": 1}, templates=["scaffold"], removed_residues=[{"reason": "upstream"}])
    upstream.save(source.with_suffix(".dat"))
    dest = tmp_path/"run"
    report = reconstruct(source, dest, set(), [ACT])
    assert report["status"] == "accepted"
    assert report["upstream_dat"]["inherited"] == 1
    assert report["pair"]["added"] == 2
    merged = DatRecord.load(dest/"accepted/output.dat")
    assert merged.added_keys() == upstream.added_keys() | {("a", "1", "A", "CH3"), ("A", "1", "A", "CH3")}
    assert merged.residue_summary == {"a/ACT1": {"heavy": 2, "hydrogen": 0}, "A/ACT1": {"heavy": 1, "hydrogen": 0}}
    assert (merged.templates, merged.target_chains, merged.removed_residues) == (
        upstream.templates, upstream.target_chains, upstream.removed_residues)
    assert DatRecord.load(source.with_suffix(".dat")) == upstream


@pytest.mark.parametrize("damage", ["duplicate", "absent", "element", "chain", "icode"])
def test_sidecar_identity_errors_do_not_publish(tmp_path, damage):
    source = tmp_path/"input.pdb"
    source.write_text(acetate("a", 1, 0)+"END\n")
    row = dict(chain="a", resid="1", icode="A", resname="ACT", atom="O", element="O")
    entries = [row]
    if damage == "duplicate":
        entries.append(row.copy())
    else:
        row.update({"absent": {"atom": "CH3"}, "element": {"element": "C"},
                    "chain": {"chain": "A"}, "icode": {"icode": ""}}[damage])
    DatRecord(added_atoms=entries).save(source.with_suffix(".dat"))
    dest = tmp_path/"run"
    result = reconstruct(source, dest, set(), [ACT])
    assert result["status"] == "refused" and "upstream .dat atom" in result["reason"]
    assert not (dest/"accepted").exists()


@pytest.mark.parametrize("label", ["a:1:A", "a:1"])
def test_upstream_state_conflict_refused_before_construction(tmp_path, label):
    source = tmp_path/"input.pdb"
    line = _format_generated_atom(serial=1, name="CA", element="C", position=(0., 0., 0.),
                                  residue_name="ASP", chain_id="a", sequence_number="1",
                                  insertion_code="A" if label.endswith(":A") else "")
    source.write_text("ATOM  "+line[6:]+"END\n")
    DatRecord(variant_overrides={label: "ASH"}).save(source.with_suffix(".dat"))
    dest = tmp_path/"run"
    result = reconstruct(source, dest, {"ASP"})
    assert result["status"] == "refused" and "conflicting upstream variant" in result["reason"]
    assert not (dest/"sites").exists()


@pytest.mark.parametrize(("acid", "neutral", "oxygens", "h"), [
    ("GLU", "GLH", ("OE1", "OE2"), "HE2"), ("ASP", "ASH", ("OD1", "OD2"), "HD2"),
])
def test_declared_carboxylate_retains_named_oxygen_pair_and_distinct_neutral_route(acid, neutral, oxygens, h):
    identity = ComponentInstanceRef(1, "a", "10", "B")
    charged = authority_for(acid, acid, identity, {}, parent=carboxylate_parent(acid))
    reference = authority_for(acid, neutral, identity, {})
    assert charged.state.graph.net_charge == -1 and reference.state.graph.net_charge == 0
    c_atoms = {a.name: a for a in charged.state.graph.atoms}
    n_atoms = {a.name: a for a in reference.state.graph.atoms}
    assert c_atoms.keys() == n_atoms.keys()-{h}
    assert [c_atoms[n].formal_charge for n in oxygens] == [0, -1]
    assert all(c_atoms[n] == n_atoms[n] for n in c_atoms.keys()-set(oxygens))
    for oxygen in oxygens:
        bond, = [b for b in charged.state.graph.bonds if oxygen in (b.atom1, b.atom2)]
        assert 1.21 < bond.ideal_length < 1.27
    assert charged.parent.verified_cip == reference.parent.verified_cip
