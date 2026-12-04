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
