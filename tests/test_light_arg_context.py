"""Fixture and independent checker tests only; no optimizer execution."""

import math
from itertools import combinations
from pathlib import Path

import pytest
from scripts import light_arg_context as ctx


@pytest.mark.parametrize("kind", ctx.GROUPS)
def test_transplant_preserves_donor_geometry(kind):
    source, key, *_ = ctx.GROUPS[kind]
    original = [
        line
        for line in Path(f"tests/fixtures/{source}.pdb").read_bytes().splitlines()
        if line.startswith(b"HETATM") and line[17:26] == key.encode()
    ]
    base = b"ATOM    839  NH1 ARG A  89      17.719  17.593  19.881  1.00  0.00           N\nEND\n"
    for mode in ("contact", "far"):
        data, _ = ctx.transplant(base, kind, mode)
        placed = [line for line in data.splitlines() if line.startswith(b"HETATM")]
        for src, dst in zip(original, placed, strict=True):
            assert src[11:21] == dst[11:21]
            assert src[54:] == dst[54:]
            assert dst[21:22] == b"z"
        for i, j in combinations(range(len(original)), 2):
            assert math.dist(ctx.xyz(placed[i]), ctx.xyz(placed[j])) == pytest.approx(
                math.dist(ctx.xyz(original[i]), ctx.xyz(original[j])), abs=0.002
            )


@pytest.fixture
def frozen():
    if not ctx.START.is_file():
        pytest.skip("local staged ARG start unavailable")
    return ctx.panel()


def test_locked_inputs(frozen, tmp_path):
    for key, data in frozen.items():
        (tmp_path / key).write_bytes(data)
    plan = ctx.verify(tmp_path)
    assert len(plan["cases"]) == 11
    for mode, pair in [("forward", b"  839 9002"), ("reverse", b" 9002  839")]:
        assert b"CONECT" + pair + b"\n" in frozen[f"SO4-refuse-{mode}.pdb"]
    (tmp_path / "DAN-far.pdb").write_bytes(b"END\n")
    with pytest.raises(ValueError, match="changed frozen"):
        ctx.verify(tmp_path)


def test_independent_record_audit(frozen):
    data = frozen["SO4-contact.pdb"]
    coords = {ctx.name(l): ctx.xyz(l) for l in data.splitlines() if ctx.target(l)}
    h = {n: (coords[c][0] + 1, *coords[c][1:]) for c, g in ctx.H_GROUPS.items() for n in g.split()}
    result = dict(
        candidate={n: coords[n] for n in ctx.HEAVY},
        hydrogens=h,
        before=1,
        after=0,
        issues=[],
        output=data,
    )
    ctx.audit(data, result)
    for token in (b"CONECT", b"HOH", b"SO4", b"  0.00           N"):
        with pytest.raises(ValueError, match="PDB edit"):
            ctx.audit(data, dict(result, output=data.replace(token, b"?", 1)))
    with pytest.raises(ValueError, match="attachment"):
        ctx.audit(data, dict(result, hydrogens=dict(h, HE=coords["NE"])))
    with pytest.raises(ValueError, match="score"):
        ctx.audit(data, dict(result, after=math.nan))
    with pytest.raises(ValueError, match="bad CONECT"):
        ctx.inspect_input(data.replace(b"CONECT 9001", b"CONECT99999", 1))
