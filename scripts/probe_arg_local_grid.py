"""Build reference-free matched ARG shortlists; optionally expand every admitted coarse pose."""
import argparse
import json
import shutil
from pathlib import Path

from scripts.probe_h_ranked_rotamers import select
from scripts.probe_public_branch_panel import sha


def fine_grid(starts):
    angles = set(starts)
    for start in starts:
        for axis in range(len(start)):
            for step in (-10, 10):
                turn = (start[axis] + step + 180) % 360 - 180
                angles.add((*start[:axis], turn, *start[axis+1:]))
    return sorted(angles)


def main(plan, out, prior):
    cases = json.loads(plan.read_bytes())
    out.mkdir()
    pool, shortlist = out/"pool", out/"shortlist"
    pool.mkdir()
    shortlist.mkdir()
    for case in cases:
        src = Path(case["input"])
        target, = case["targets"]
        if target["res"] != "ARG" or sha(src.read_bytes()) != case["source_sha"]:
            raise ValueError("unexpected residue or changed source")
        label = case["label"]
        directory = pool/label
        directory.mkdir()
        grid = None
        if prior:
            kept = json.loads((prior/label/"selection.json").read_bytes())["trials"]
            grid = fine_grid([tuple(t["angles"]) for t in kept if "energy_kj_mol" in t])
        select(src.parent/"shared-heavy/prepared.pdb", src.read_bytes(), target, directory,
               retain_eligible=True, angle_grid=grid)
        trials = json.loads((directory/"selection.json").read_bytes())["trials"]
        valid = [i for i, t in enumerate(trials) if "energy_kj_mol" in t]
        chosen = sorted(valid, key=lambda i: (trials[i]["energy_kj_mol"], i))[:8]
        chosen.extend(i for i in valid if not any(trials[i]["angles"]) and i not in chosen)
        dest = shortlist/label
        dest.mkdir()
        for i in chosen:
            name = f"pose-{i}-run-1"
            shutil.copytree(directory/name, dest/name)
        (dest/"indices.json").write_text(json.dumps(chosen))
    (out/"plan.json").write_text(json.dumps(cases, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("plan", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--prior", type=Path)
    args = parser.parse_args()
    main(args.plan, args.out, args.prior)
