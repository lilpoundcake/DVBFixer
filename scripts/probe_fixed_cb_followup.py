"""Verify ordinary prepare against the fixed-CB pilot; freeze new sites before running arms."""

import csv
import json
import math
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from scripts.chemical_reconstruction_file_controls import inventory
from scripts.probe_prepared_branch_grid import remove_records
from scripts.probe_public_branch_panel import ROOT, assess, execute, key, records, save, sha, xyz


def run(previous, out):
    out.mkdir()
    pilot = json.loads((previous / "plan.json").read_bytes())
    used = {c["label"] for c in pilot}
    cases = []
    for pdb_id in sorted({c["label"].split("-")[0] for c in pilot}):
        parent = previous / "parents" / pdb_id / "parent.pdb"
        src = parent.read_bytes()
        if sha(src) != json.loads(parent.with_name("preflight.json").read_bytes())["parent_sha"]:
            raise ValueError("unqualified parent")
        groups = {}
        for line in records(src):
            if line.startswith(b"ATOM"):
                groups.setdefault(key(line)[:3], {})[key(line)[3]] = line
        sites = list(groups)
        for res, tip in (("THR", "OG1"), ("VAL", "CG1")):
            enrolled = 0
            for i, site in enumerate(sites[1:-1], 1):
                group = groups[site]
                if group["CA"][17:20].decode() != res or not all(
                    not l[16:17].strip() and float(l[54:60]) == 1 for l in group.values()
                ):
                    continue
                label = f"{pdb_id}-{res}-{site[0]}{site[1]}{site[2]}"
                if label in used or not sites[i - 1][0] == site[0] == sites[i + 1][0]:
                    continue
                if not all(
                    1 <= math.dist(xyz(a), xyz(b)) <= 1.8
                    for a, b in (
                        (groups[sites[i - 1]]["C"], group["N"]),
                        (group["C"], groups[sites[i + 1]]["N"]),
                    )
                ):
                    continue
                folder = out / label
                folder.mkdir()
                path = folder / "input.pdb"
                masked = remove_records(src, {int(group[n][6:11]) for n in (tip, "CG2")})
                if list(inventory(masked).values()) != [sorted((tip, "CG2"))]:
                    raise ValueError("invalid mask")
                path.write_bytes(masked)
                case = dict(
                    label=label,
                    res=res,
                    site=site,
                    tip=tip,
                    input=str(path),
                    original=str(parent),
                    original_sha=sha(src),
                    source_sha=sha(masked),
                )
                cases.append(case)
                enrolled += 1
                if enrolled == 2:
                    break
    save(out / "plan.json", cases)
    overlay = out / "old-control"
    (overlay / "scripts").mkdir(parents=True)
    for sub in ("src", "tests", "docs"):
        (overlay / sub).symlink_to(ROOT / sub)
    (overlay / "scripts/reconstruct_missing_atoms.py").write_text(
        f"import sys, functools\nsys.path.insert(0,{str(ROOT)!r})\n"
        "from scripts import chemical_reconstruction_sidechain_only as side\n"
        "side.sidechain_site=functools.partial(side.sidechain_site,fixed_cb_axis=False)\n"
        "from scripts.reconstruct_missing_atoms import main\nsys.exit(main())\n"
    )
    arms = ("current", "prior", "legacy")
    with ThreadPoolExecutor(5) as pool:
        list(pool.map(execute, [(c, a, overlay) for c in cases for a in arms]))
    rows = []
    for c in cases:
        src = records(Path(c["input"]).read_bytes())
        before = {key(l): xyz(l) for l in src}
        for a in arms:
            r = assess(c, a)
            if r["published"]:
                path = Path(c["input"]).parent / a / "prepared.pdb"
                after = {
                    key(l): xyz(l)
                    for l in records(path.read_bytes())
                    if l[76:78].strip() not in (b"H", b"D")
                }
                tips = {(*c["site"], n) for n in (c["tip"], "CG2")}
                r["fixed_and_exact"] = after.keys() == before.keys() | tips and all(
                    after[k] == v for k, v in before.items()
                )
            r["arm"] = {"current": "fixed-CB", "prior": "old", "legacy": "PDBFixer"}[a]
            rows.append(r)
    with (out / "scores.csv").open("x") as f:
        writer = csv.DictWriter(
            f, fieldnames=dict.fromkeys(k for r in rows for k in r), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    run(*(Path(p).resolve() for p in sys.argv[1:]))
