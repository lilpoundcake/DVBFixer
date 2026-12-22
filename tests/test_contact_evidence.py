from scripts.ccd_pairs import DOC, broad, hit, quality, read


def test_contact_readback_and_selected_hits():
    def table(name):
        return read(DOC / f"contact-{name}-2026-12-22.csv")

    all_rows = table("all")
    ceiling = table("ceiling")
    selected = table("winners") + [r for r in table("water") if r["arm"].endswith("_no_hoh")]
    assert len(ceiling) == 34 and len(all_rows) == 170
    for row in ceiling:
        d = row["source_sha"]
        current = [r for r in all_rows if r["source_sha"] == d]
        assert len(current) == 5
        valid = {r["index"]: r for r in current if r["index"]}
        assert len(valid) == int(row["admitted"])
        assert sum(map(broad, current)) == int(row["broad"])
        assert sum(map(quality, current)) == int(row["quality"])
        assert sum(map(hit, current)) == int(row["full"])
        picks = [r for r in selected if r["source_sha"] == d]
        assert len({r["arm"] for r in picks}) == 6
        for pick in picks:
            result = valid[pick["index"]]
            assert pick["staged_sha"] == result["staged_sha"]
            assert int(row[pick["arm"]]) == hit(result)
    for row in table("summary"):
        if row["panel"] == "all":
            assert int(row["hits"]) == sum(int(r[row["arm"]]) for r in ceiling)
