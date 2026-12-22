import numpy as np
import pytest
from scripts.dec22_aliphatic import graph_data, place, rewrite

from dvbfixer.ffutils.dat import DatRecord

SITE = ("a", "42", "B")


@pytest.mark.parametrize("res,count", [("ALA", 3), ("VAL", 7), ("LEU", 9), ("ILE", 9), ("MET", 7)])
def test_graph_labels_follow_heavy_frame(res, count):
    ideal, heavy, _, groups = graph_data(res, SITE)
    rotation = np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
    p = {n: ideal[n] @ rotation + 5 for n in heavy}
    points = place(res, SITE, p)
    assert len(points) == count
    for c, hs in groups.items():
        for h in hs:
            v = points[h] - p[c]
            assert np.linalg.norm(v) == pytest.approx(1.09)
            expected = (ideal[h] - ideal[c]) @ rotation
            assert v @ expected / (1.09 * np.linalg.norm(expected)) > 0.95
    with pytest.raises(ValueError, match="heavy"):
        place(res, SITE, p | points)
    with pytest.raises(ValueError, match="degenerate"):
        place(res, SITE, p | {"CB": p["CA"]})


def test_blind_rewrite_and_exact_ownership():
    ideal, heavy, _, groups = graph_data("ALA", SITE)
    record = DatRecord()
    rows = []
    for i, (name, point) in enumerate(ideal.items(), 1):
        fields = "".join(f"{x:8.3f}" for x in point) if name in heavy else " " * 24
        rows.append(
            f"ATOM  {i:5} {name:>4} ALA a  42B   {fields}  1.00  0.00          {name[0]:>2}\n"
        )
    for h in groups["CB"]:
        record.added_atoms.append(
            dict(chain="a", resid="42", icode="B", resname="ALA", atom=h, element="H")
        )
    raw = "".join(rows).encode()
    result = rewrite(raw, record, "ALA", SITE)
    assert result != raw
    assert rewrite(result, record, "ALA", SITE) == result
    record.added_atoms.append(record.added_atoms[0].copy())
    with pytest.raises(ValueError, match="ownership"):
        rewrite(raw, record, "ALA", SITE)
    record.added_atoms.pop()
    record.added_atoms[0]["icode"] = ""
    with pytest.raises(ValueError, match="ownership"):
        rewrite(raw, record, "ALA", SITE)
