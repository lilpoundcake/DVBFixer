import warnings

import numpy as np
import pytest

from dvbfixer import cluster

mda = pytest.importorskip("MDAnalysis")


def atom_lines(path):
    return [line for line in path.read_text().splitlines() if line.startswith(("ATOM  ", "HETATM"))]


def test_cluster_gro_xtc(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    gro = tmp_path / "md_0_100.gro"
    xtc = tmp_path / "traj_centered.xtc"
    gro.write_text(
        "N-linked sugar\n5\n"
        "    1ASN     CB    1   0.000   0.000   0.000\n"
        "    1ASN     CG    2   0.150   0.000   0.000\n"
        "    1ASN    ND2    3   0.150   0.140   0.000\n"
        "    2NAG     C1    4   0.150   0.140   0.140\n"
        "    2NAG     O5    5   0.290   0.140   0.140\n"
        "   3.00000   3.00000   3.00000\n"
    )
    u = mda.Universe(str(gro), dt=1)
    with mda.Writer(str(xtc), n_atoms=5, dt=1) as writer:
        writer.write(u)
        u.atoms[-1].position = [0.1, 1.4, 1.4]
        writer.write(u)

    args = [gro.name, xtc.name]
    with warnings.catch_warnings():
        warnings.filterwarnings("error", category=UserWarning, module=r"MDAnalysis\.coordinates\.PDB")
        cluster.main(["--separate-pdb", *args])
        cluster.main(args)

    combined = tmp_path / "traj_centered_representatives.pdb"
    assert combined.read_text().count("ENDMDL") == 2
    for i in range(2):
        separate = tmp_path / f"traj_centered_cluster_{i}.pdb"
        atoms = atom_lines(separate)
        assert atoms == atom_lines(combined)[5 * i:5 * i + 5]
        assert [line[:6] for line in atoms] == ["ATOM  "] * 3 + ["HETATM"] * 2
        assert all(line[21] == " " and line[54:66] == "  1.00  0.00" for line in atoms)
        assert "CRYST1   30.000" in separate.read_text()
        assert f"REMARK   Cluster {i}, frame {i}" in combined.read_text()
        assert "REMARK   Aligned on resid 1" in separate.read_text()
    assert not np.isclose(float(atom_lines(combined)[4][30:38]), float(atom_lines(combined)[9][30:38]))


@pytest.mark.parametrize("separate", [False, True])
def test_pdb_metadata_and_selected_bonds(tmp_path, separate):
    source = tmp_path / "input.pdb"
    source.write_text(
        "CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1           1\n"
        "ATOM      1  CB  ASN A   1       0.000   0.000   0.000  1.00  0.00           C  \n"
        "ATOM      2  C1 ANAG d   2B      1.000   0.000   0.000  0.75 12.50           C  \n"
        "HETATM    3  O5  NAG D   3       2.000   0.000   0.000  1.00  0.00           O1-\n"
        "HETATM    4  C1  NAG X   4       3.000   0.000   0.000  1.00  0.00           C  \n"
        "HETATM    5  C1  NAG     5       4.000   0.000   0.000  1.00  0.00           C  \n"
        "CONECT    2    3\nEND\n"
    )
    u = mda.Universe(str(source))
    chains = u.atoms.chainIDs.copy()
    path, = cluster.write_representative_pdbs(
        u, tmp_path / "out", [0], [0], select="resname NAG", separate=separate,
    )
    np.testing.assert_array_equal(u.atoms.chainIDs, chains)
    lines = atom_lines(tmp_path / path)
    assert [line[21] for line in lines] == ["d", "D", "X", " "]
    assert lines[0].startswith("ATOM  ")
    assert lines[0][16:27] == "ANAG d   2B"
    assert lines[0][54:66] == "  0.75 12.50"
    assert lines[1][76:80] == " O1-"
    assert "CONECT    1    2" in (tmp_path / path).read_text()
