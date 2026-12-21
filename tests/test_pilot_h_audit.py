import numpy as np
import pytest
from scripts.chemical_reconstruction_geometry_comparison import authority
from scripts.pilot_h_audit import audit

SITE = ("a", "68", "B")


def _write(path, name="ARG", change=None):
    p = {a.name: np.array(a.ideal_position) for a in authority(name, name, *SITE).state.graph.atoms}

    def unit(v):
        return v / np.linalg.norm(v)

    left = p["N"] - 1.33 * unit(unit(p["H"] - p["N"]) + unit(p["CA"] - p["N"]))
    right = p["C"] + 1.33 * unit(p["C"] - p["CA"])
    if change:
        change(p)
    rows = [("C", "ALA a  68 ", left)]
    rows.extend((atom, f"{name} a  68B", pos) for atom, pos in p.items())
    rows.extend([("N", "PRO a  71 ", right), ("C", "UNK A  68B", right)])
    path.write_text(
        "".join(
            f"ATOM  {i:5} {a:>4} {r}   {x:8.3f}{y:8.3f}{z:8.3f}{1:6.2f}{0:6.2f}          {a[0]:>2}\n"
            for i, (a, r, (x, y, z)) in enumerate(rows, 1)
        )
    )


@pytest.mark.parametrize("name", ["ARG", "GLN"])
def test_internal_site_and_fresh_read(tmp_path, name):
    path = tmp_path / "model.pdb"
    _write(path, name)
    result = audit(path, SITE)
    assert result["site_pass"] and result["side_NH_plane_max_A"] < 0.2
    _write(path, name, lambda p: p.update(H=p["N"] + 1.2 * (p["H"] - p["N"])))
    result = audit(path, SITE)
    assert not result["site_pass"] and result["worst_H"] == "H"
    assert result["site_bond_gt005"] == 1 and not result["site_angle_gt15"]


def test_plane_and_pyramidalization(tmp_path):
    path = tmp_path / "site.pdb"

    def twist(p):
        axis = p["NH1"] - p["CZ"]
        axis /= np.linalg.norm(axis)
        for h in ("HH11", "HH12"):
            v = p[h] - p["NH1"]
            p[h] = p["NH1"] + np.cross(axis, v) + axis * (axis @ v)

    _write(path, change=twist)
    result = audit(path, SITE)
    assert not result["site_pass"] and result["side_NH_plane_max_A"] > 0.8
    assert not result["site_angle_gt15"] and result["NH2_max_deficit_deg"] < 10

    def distort(p):
        normal = np.cross(p["NE"] - p["CZ"], p["NH1"] - p["CZ"])
        p["HH11"] = p["NH1"] + 1.01 * normal / np.linalg.norm(normal)

    _write(path, change=distort)
    result = audit(path, SITE)
    assert not result["site_pass"] and not result["site_bond_gt005"]
    assert result["site_angle_gt15"] >= 2 and result["NH2_max_deficit_deg"] > 10
    assert result["side_NH_plane_max_A"] > 0.9 and result["plane_H"] == "HH11"


def test_invalid_site_graph(tmp_path):
    path = tmp_path / "site.pdb"
    _write(path)
    lines = path.read_text().splitlines(keepends=True)
    for data in (
        lines[1:],
        [lines[0], "TER\n", *lines[1:]],
        lines[:2] + lines[3:],
        lines[:2] + lines[1:],
        [*lines, "CONECT    2    4\n"],
    ):
        path.write_text("".join(data))
        with pytest.raises(ValueError):
            audit(path, SITE)
