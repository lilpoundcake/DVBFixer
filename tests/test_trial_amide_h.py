import numpy as np
import pytest
from scripts.trial_amide_h import FRAME, authority, geometry, names, place, rewrite

from dvbfixer.ffutils.dat import DatRecord

SITE = ("d", "82", "A")


@pytest.mark.parametrize("res,cis,trans", [("GLN", "HE21", "HE22"), ("ASN", "HD22", "HD21")])
def test_plane_and_graph_names(res, cis, trans):
    upstream, c, o, n = FRAME[res]
    heavy = {c: (0, 0, 0), o: (-0.6, 1, 0), n: (1.3, 0, 0)}
    built = place(res, SITE, heavy)
    assert names(res, SITE) == (cis, trans)
    assert built[cis][1] > 0 > built[trans][1]
    points = {k: np.array(v) for k, v in heavy.items()} | {upstream: np.array([-1, -1, 0])}
    stats = geometry(res, SITE, points | built)
    assert stats["geometry_ok"] and stats["names_ok"]
    assert max(stats[k] for k in ("bond_err_A", "angle_err_deg", "CON_plane_A")) < 1e-10
    swapped = geometry(res, SITE, points | {cis: built[trans], trans: built[cis]})
    assert swapped["geometry_ok"] and not swapped["names_ok"]
    with pytest.raises(ValueError, match="degenerate"):
        place(res, SITE, heavy | {o: (-1, 0, 0)})
    with pytest.raises(ValueError, match="only"):
        place(res, SITE, heavy | built)


@pytest.mark.parametrize("res", ["GLN", "ASN"])
def test_only_owned_h_and_independent_of_start(res):
    graph = authority(res, res, *SITE).state.graph
    record = DatRecord()
    rows = []
    for i, a in enumerate(graph.atoms, 1):
        if a.name in names(res, SITE):
            record.added_atoms.append(
                dict(chain="d", resid="82", icode="A", resname=res, atom=a.name, element="H")
            )
        coords = "".join(f"{x:8.3f}" for x in a.ideal_position)
        rows.append(
            f"ATOM  {i:5} {a.name:4} {res} d  82A   {coords}  1.00  0.00          {a.element:>2}\n".encode()
        )
    raw = b"".join(rows)
    result = rewrite(raw, record, res, SITE)
    changed = []
    for line, new in zip(rows, result.splitlines(True), strict=True):
        if line[12:16].decode().strip() in names(res, SITE):
            assert line[:30] + line[54:] == new[:30] + new[54:]
            changed.append(line[:30] + b"  99.999" * 3 + line[54:])
        else:
            assert line == new
            changed.append(line)
    assert rewrite(b"".join(changed), record, res, SITE) == result
    record.added_atoms[0]["icode"] = ""
    with pytest.raises(ValueError, match="ownership"):
        rewrite(raw, record, res, SITE)
