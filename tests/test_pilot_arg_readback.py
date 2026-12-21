import pytest
from scripts.pilot_arg_crosscheck import repair
from scripts.pilot_arg_probe import severe
from scripts.pilot_arg_readback import selections

from dvbfixer.ffutils.dat import DatRecord


def test_analytic_repair_refuses_unowned_hydrogens():
    with pytest.raises(ValueError, match="unowned"):
        repair(b"", DatRecord(), ("A", "1", ""))


def test_probe_contacts_count_unordered_pairs_and_exclude_hydrogen_bonds():
    atoms = {("A", "1", "", n): " " * 17 + "ARG" for n in ("CG", "CD")}

    def line(kind, gap, reverse=False):
        labels = [f" A   1 ARG {n:<4} " for n in ("CG", "CD")]
        if reverse:
            labels.reverse()
        return ":".join(["", "1->1", kind, *labels, "2", str(gap)] + [""] * 13)

    clashes = line("bo", -0.4) + "\n" + line("so", -0.5, True)
    assert len(severe(clashes, atoms)) == 1
    assert not severe(clashes + "\n" + line("hb", -0.5), atoms)
    assert not severe(line("so", -0.399), atoms)


def test_replay_requires_unique_mask_and_admitted_index():
    panel = dict(case=dict(label="mask"), poses={"0": {}, "17": {}})
    panels = {"sha": panel}
    row = dict(case="mask", source_sha="sha", index="0")
    assert list(selections(panels, [row])) == [(panel, "0")]
    assert list(selections(panels, [dict(row, index="")])) == [(panel, "")]
    for bad in ([row, row], [dict(row, case="other")], [dict(row, index="1")]):
        with pytest.raises(ValueError):
            list(selections(panels, bad))
    with pytest.raises(KeyError):
        list(selections(panels, [dict(row, source_sha="other")]))
