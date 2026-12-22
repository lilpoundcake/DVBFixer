import pytest
from scripts import light_arg_time as timing


def test_hash_gate(tmp_path):
    path = tmp_path / "input.pdb"
    path.write_bytes(b"input")
    assert timing.checked(path, timing.digest(b"input")) == b"input"
    with pytest.raises(ValueError, match="SHA-256"):
        timing.checked(path, timing.digest(b"changed"))


def test_start_order():
    ids = ["523", "527", "657", "529", "546"]
    attempts = [{"index": i} for i in ids]
    trace = [{"source_sha": "abc", "attempts": attempts}]
    assert timing.starts(trace, "abc") == ids
    attempts[-1] = attempts[0]
    with pytest.raises(ValueError):
        timing.starts(trace, "abc")


def test_preservation():
    water = b"HETATM    1  O   HOH a  12       1.000   2.000   3.000  1.00 20.00           O\n"
    cb = b"ATOM      2  CB  ARG A  12B      1.000   2.000   3.000  1.00 20.00           C\n"
    source = water + cb
    added = b"".join(cb.replace(b"CB ", name.encode().ljust(3)) for name in timing.MASK)
    site = ("A", "12", "B")
    assert timing.audit(source, source + added, site)["heterogens"] == 1
    for bad in (cb, source.replace(b"a ", b"A "), source.replace(b"1.000", b"1.001")):
        with pytest.raises(ValueError, match="Observation|additions"):
            timing.audit(source, bad + added, site)
    with pytest.raises(ValueError, match="additions"):
        timing.audit(source, source + added, ("A", "12", ""))


def test_median_of_totals_excludes_warmup():
    rows = [
        dict(round=i, kernel_s=sum(times), starts_s=times, peak_mib=10)
        for i, times in enumerate(([99, 99], [1, 4], [4, 1], [1, 1]))
    ]
    assert timing.summarize(rows) == dict(kernel_s=5, starts_s=[1, 1], peak_mib=10)
