import pytest
from scripts.ten_grid import Template, fast, strict

SITE = ("a", "82", "B")


def template():
    rows = [
        f"ATOM  {i:5} {name:>4} ARG a  82B   {i:8.3f}   1.000   2.000  1.00  0.00          {name[0]:>2}  \n"
        for i, name in enumerate(["CB", *fast.light.NAMES], 1)
    ]
    return Template(("HEADER    CONTROL\n" + "".join(rows) + "TER\nEND\n").encode(), SITE)


def test_roundtrip_generated_only():
    t = template()
    pose = {name: (1.2229, -3, 5) for name in fast.light.NAMES}
    out = t.render(pose)
    read = strict.inventory(out)
    assert read[*SITE, "CB"] == t.base[*SITE, "CB"]
    assert len(t.moving(out)) == 6
    for k, line in t.moving(out).items():
        assert line == read[k]
        assert strict.xyz(line) == (1.223, -3, 5)
    with pytest.raises(ValueError, match="atom order"):
        t.render(dict(reversed(list(pose.items()))))


@pytest.mark.parametrize("index", [0, 1, 2, 3, 4, 5])
def test_reject_edits_outside_moving_fields(index):
    t = template()
    _, i, _ = t.fields[index]
    for pos in (0, i + 29, i + 54, -1):
        edited = bytearray(t.seed)
        edited[pos] ^= 1
        with pytest.raises(ValueError, match="fixed bytes"):
            t.moving(bytes(edited))


@pytest.mark.parametrize("bad", [float("inf"), float("nan"), -1000.0, 99999.0])
def test_bad_position(bad):
    with pytest.raises(ValueError, match="invalid XYZ"):
        template().render({n: (0, 0, bad) for n in fast.light.NAMES})


def test_wrong_dimension_even_when_total_width_matches():
    with pytest.raises(ValueError, match="invalid XYZ"):
        template().render({n: (12345678.0, 12345678.0) for n in fast.light.NAMES})


def test_preserve_historical_fifteen_start_admission():
    from scripts.ten_grid import first_ten

    for n in range(10, 15):
        with pytest.raises(ValueError, match="insufficient"):
            first_ten(iter(range(n)))
    stream = iter(range(81))
    assert first_ten(stream) == list(range(10))
    assert next(stream) == 15
