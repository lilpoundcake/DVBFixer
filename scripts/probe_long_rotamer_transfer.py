"""First eligible internal site per long-chain family on three held-out parents."""
import argparse
import csv
import json
import math
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from scripts.probe_long_rotamer_availability import main as score_grid
from scripts.probe_matched_coverage import LONG, declare, evaluate, execute, groups
from scripts.probe_prepared_branch_grid import baseline
from scripts.probe_public_branch_panel import ROOT, sha, xyz
from scripts.probe_shared_heavy_panel import execute as shared_prepare
from scripts.probe_shared_metal_repairs import check as check_saved_parent
from scripts.readback_matched_coverage import readback


def main(out, sources=None, *, prepare_only=False, sites_per_parent=None, target_chains=None):
    if sites_per_parent is not None and sites_per_parent < 1:
        raise ValueError("sites_per_parent must be positive")
    out.mkdir()
    fixtures = ROOT / "tests/fixtures/protein_context"
    sources = sources or [fixtures / "scoring_followup/1AKI.pdb", fixtures / "scoring_followup/1BTA.pdb",
               fixtures / "ncac_followup/1PGB.pdb"]
    cases = []
    parents = []
    for source in sources:
        allowed = None if target_chains is None else target_chains[source.stem]
        folder = out / source.stem
        spec = dict(original=str(source), original_sha=sha(source.read_bytes()))
        if allowed is not None:
            spec["target_chains"] = allowed
        try:
            path = baseline(spec, folder)
        except (ValueError, FileNotFoundError) as exc:
            parents.append(spec | {"status": "refused", "reason": str(exc)})
            continue
        pre = json.loads(path.with_name("preflight.json").read_bytes())
        shared_prepare(dict(input=str(path), targets=[]))
        saved = folder / "shared-heavy/prepared.pdb"
        checks = check_saved_parent(saved, path, False) if saved.exists() else {}
        if (not checks or not all(checks.values()) or
                not pre["particles"]["current"] == pre["particles"]["legacy"] == checks["particles"]):
            parents.append(spec | {"status": "refused", "reason": "parent readback failed", "shared": checks})
            continue
        parents.append(spec | {"status": "accepted", "shared": checks, **pre})
        rows = list(groups(path.read_bytes()).items())
        used = set()
        start = len(cases)
        for (prev, left), (site, group), (following, right) in zip(rows, rows[1:], rows[2:]):
            if allowed is not None and site[0] not in allowed:
                continue
            name = group["CA"][17:20].decode()
            if name not in LONG or (sites_per_parent is None and name in used) or str(site) in pre["completed_background"]:
                continue
            mask = LONG[name][-1].split()
            if (not set(mask) <= group.keys() or not prev[0] == site[0] == following[0]
                    or any(l[16:17].strip() or float(l[54:60]) != 1 for l in group.values())
                    or not all(1 <= math.dist(xyz(a), xyz(b)) <= 1.8 for a, b in
                               ((left["C"], group["N"]), (group["C"], right["N"])))):
                continue
            cases.append(declare(out, path, "long", "after-CB", {site: mask}))
            used.add(name)
            if len(cases) - start == sites_per_parent:
                break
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
    if not prepare_only:
        for expand, name in ((False, "coarse"), (True, "expanded")):
            score_grid(out, out / name, expand=expand)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("sources", type=Path, nargs="*")
    parser.add_argument("--prepare-only", action="store_true", help="Skip the separate heavy-only oracle/packing trial.")
    parser.add_argument("--sites-per-parent", type=int, help="First N eligible sites in file order, allowing repeated families.")
    parser.add_argument("--target-chains", type=Path, help="JSON mapping PDB stem to exact eligible chain IDs; retain the full complex.")
    args = parser.parse_args()
    main(args.out.resolve(), [p.resolve() for p in args.sources], prepare_only=args.prepare_only,
         sites_per_parent=args.sites_per_parent,
         target_chains=json.loads(args.target_chains.read_bytes()) if args.target_chains else None)
