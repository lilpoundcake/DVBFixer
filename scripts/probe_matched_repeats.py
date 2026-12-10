"""Matched HIP override controls and repeated identical borderline-H masks."""

import json
import sys
from pathlib import Path

from scripts.probe_matched_coverage import declare, finish
from scripts.probe_public_branch_panel import ROOT


def main(out):
    out.mkdir()
    cases = []
    parent_root = ROOT / "tmp/prepared-grid-03/parents"
    previous = {
        c["label"]: c
        for c in json.loads((ROOT / "tmp/fixed-cb-release-check-01/plan.json").read_bytes())
    }
    for pdb_id, number in (("1IGD", "6"), ("1FNA", "39")):
        p = parent_root / pdb_id / "parent.pdb"
        pin = previous[f"{pdb_id}-THR-A{number}"]["source_sha"]
        for i in range(1, 6):
            c = declare(
                out,
                p,
                "repeat-H",
                "borderline",
                {("A", number, ""): ["CG2", "OG1"]},
                suffix=f"-r{i}",
            )
            assert c["source_sha"] == pin
            cases.append(c)
    for c in json.loads((ROOT / "tmp/paired-coverage-main-01/plan.json").read_bytes()):
        t = c["targets"][0]
        if c["section"] != "ring" or t["res"] != "HIS":
            continue
        site = tuple(t["site"])
        r = declare(
            out, Path(c["parent"]), "HIS-state", c["depth"], {site: t["names"]}, flags=c["flags"]
        )
        assert r["source_sha"] == c["source_sha"] and not site[2]
        r["legacy_flags"] = ["--mutate", f"{site[0]}:{site[1]}:HIP"]
        cases.append(r)
    finish(out, cases)


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
