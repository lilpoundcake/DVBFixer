from scripts.ccd_pairs import DOC, hit, pairs, read, summarize


def test_refusals_and_quality_failures_stay_distinct():
    a = dict(
        source_sha="a", pdb_sha="p", after_failed="", after_site="1", after_wide="0", sym_rmsd="1"
    )
    b = dict(a, source_sha="b", after_wide="1")
    c = dict(a, source_sha="c", pdb_sha="", sym_rmsd="")
    assert hit(a) and not hit(b) and not hit(c)
    stats = pairs(
        [a, b, c], {"a": dict(a, after_failed="images"), "b": dict(b, sym_rmsd="2"), "c": a}
    )
    assert stats == dict(n=1, candidate=1, control=2, closer=1, farther=0)


def test_published_paired_results():
    rows = read(DOC / "ccd-rank-2026-12-22.csv")
    expected = read(DOC / "ccd-pairs-2026-12-22.csv")
    assert [{k: str(v) for k, v in row.items()} for row in summarize(rows)] == expected
