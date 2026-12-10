"""First eligible internal site per long-chain family on three held-out parents."""
import csv
import json
import math
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from scripts.probe_long_rotamer_availability import main as score_grid
from scripts.probe_matched_coverage import LONG, declare, evaluate, execute, groups
from scripts.probe_prepared_branch_grid import baseline
from scripts.probe_public_branch_panel import ROOT, sha, xyz
from scripts.probe_shared_heavy_panel import execute as shared_prepare
from scripts.readback_matched_coverage import readback


def main(out, sources=None):
    out.mkdir()
    fixtures = ROOT / "tests/fixtures/protein_context"
    sources = sources or [fixtures / "scoring_followup/1AKI.pdb", fixtures / "scoring_followup/1BTA.pdb",
               fixtures / "ncac_followup/1PGB.pdb"]
    cases = []
    parents = []
    for source in sources:
        folder = out / source.stem
        spec = dict(original=str(source), original_sha=sha(source.read_bytes()))
        try:
            path = baseline(spec, folder)
        except (ValueError, FileNotFoundError) as exc:
            parents.append(spec | {"status": "refused", "reason": str(exc)})
            continue
        pre = json.loads(path.with_name("preflight.json").read_bytes())
        if pre["particles"]["current"] != pre["particles"]["legacy"]:
            parents.append(spec | {"status": "refused", "reason": "parent particle count mismatch"})
            continue
        parents.append(spec | {"status": "accepted", **pre})
        rows = list(groups(path.read_bytes()).items())
        used = set()
        for (prev, left), (site, group), (following, right) in zip(rows, rows[1:], rows[2:]):
            name = group["CA"][17:20].decode()
            if name not in LONG or name in used or str(site) in pre["completed_background"]:
                continue
            mask = LONG[name][-1].split()
            if (not set(mask) <= group.keys() or not prev[0] == site[0] == following[0]
                    or any(l[16:17].strip() or float(l[54:60]) != 1 for l in group.values())
                    or not all(1 <= math.dist(xyz(a), xyz(b)) <= 1.8 for a, b in
                               ((left["C"], group["N"]), (group["C"], right["N"])))):
                continue
            cases.append(declare(out, path, "long", "after-CB", {site: mask}))
            used.add(name)
    (out / "parents.json").write_text(json.dumps(parents, indent=2))
    (out / "plan.json").write_text(json.dumps(cases, indent=2))

    def run(case):
        shared_prepare(case)
        execute((case, "legacy"))

    with ThreadPoolExecutor(4) as pool:
        list(pool.map(run, cases))
    results = []
    for case in cases:
        for arm in ("shared-heavy", "legacy"):
            row = {k: str(v) for k, v in evaluate(case, arm).items()}
            readback(case, row)
            results.append(row)
    with (out / "verified.csv").open("x") as stream:
        writer = csv.DictWriter(stream, fieldnames=dict.fromkeys(k for row in results for k in row))
        writer.writeheader()
        writer.writerows(results)
    for expand, name in ((False, "coarse"), (True, "expanded")):
        score_grid(out, out / name, expand=expand)


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(), [Path(p).resolve() for p in sys.argv[2:]])
