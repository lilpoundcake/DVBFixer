import pytest
from scripts import probe_double_grid as grid


def cb(i, x):
    return (
        f"ATOM  {i:5}  CB  LYS A{i:4}    {x:8.3f}   0.000   0.000  1.00  0.00           C  \n"
    ).encode()


def test_nearest_uses_only_declared_cb():
    raw = b"".join(cb(i, x) for i, x in enumerate([20, 0, 10, 19, 30, 19.1], 1))
    targets = [dict(site=["A", str(i), ""]) for i in range(1, 6)]
    assert grid.nearest(raw, targets[::-1]) == (1, [targets[0], targets[3]])
    with pytest.raises(ValueError):
        grid.nearest(raw.replace(b" CB ", b" CG "), targets)


def test_assembly_rechecks_both_and_owns_only_insertions(tmp_path, monkeypatch):
    source = cb(1, 0) + cb(2, 5)
    targets = [dict(site=["A", str(i), ""], res="LYS", names=["CG"]) for i in (1, 2)]
    poses = [{"CG": (x, 0, 0)} for x in (1.5, 3.5)]
    seen = []

    def check(path, name, state, site, pose):
        seen.append(site)
        assert len(grid.records(grid.Path(path).read_bytes())) == 4
        return ["severe-clash"]

    monkeypatch.setattr(grid, "audit", check)
    path, issues = grid.assemble(source, targets, poses, tmp_path / "joint")
    assert seen == [tuple(t["site"]) for t in targets]
    assert issues == ["severe-clash"]
    assert grid.DatRecord.load(path.with_suffix(".dat")).added_keys() == {
        (*t["site"], "CG") for t in targets
    }
    with pytest.raises(ValueError, match="overlaps"):
        grid.assemble(path.read_bytes(), targets, poses, tmp_path / "again")


def test_cross_hydrogen_collision(monkeypatch):
    a, b = ("A", "1", ""), ("A", "2", "")
    coords = {
        (*a, "CG"): (0, 0, 0),
        (*b, "CG"): (3, 0, 0),
        (*a, "HG"): (1, 0, 0),
        (*b, "HG"): (2, 0, 0),
    }
    elements = {k: k[-1][0] for k in coords}
    graph = {k: {(*k[:3], "CG" if k[-1] == "HG" else "HG")} for k in coords}
    monkeypatch.setattr(grid, "topology", lambda _: (coords, elements, graph))
    contacts = grid.cross_contacts("unused", [dict(site=s, names=["CG"]) for s in (a, b)])
    assert ((*a, "HG"), (*b, "HG")) in contacts
