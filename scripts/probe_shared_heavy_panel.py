"""Replay a frozen protein panel with only the legacy heavy-coordinate builder changed."""
import csv
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from scripts.probe_matched_coverage import evaluate
from scripts.probe_public_branch_panel import sha
from scripts.readback_matched_coverage import readback


def execute(c):
    p = Path(c["input"])
    folder = p.parent / "shared-heavy"
    folder.mkdir()
    cmd = ["dvbfixer", "prepare", str(p), "-o", str(folder / "prepared.pdb"),
           "--heavy-backend", "chemical-reconstruction", "--atom-naming", "standard", "--keep-water"]
    for t in c["targets"]:
        if t["res"] == "HIS":
            chain, n, ic = t["site"]
            cmd.extend(["--mutate", f"{chain}:{n}{ic}:HIP"])
    with (folder / "run.log").open("w") as log:
        result = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT,
                                env=os.environ | {"OPENMM_CPU_THREADS": "1", "OMP_NUM_THREADS": "1"})
    (folder / "execution.json").write_text(json.dumps(dict(command=cmd, rc=result.returncode)))


def main(plan, out):
    cases = json.loads(plan.read_bytes())
    out.mkdir()
    for c in cases:
        raw = Path(c["input"]).read_bytes()
        if sha(raw) != c["source_sha"]:
            raise ValueError(f"{c['label']}: input checksum mismatch")
        dest = out / c["label"] / "input.pdb"
        dest.parent.mkdir()
        dest.write_bytes(raw)
        c["input"] = str(dest)
    (out / "plan.json").write_text(json.dumps(cases, indent=2))
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(execute, cases))
    rows = []
    for c in cases:
        row = {k: str(v) for k, v in evaluate(c, "shared-heavy").items()}
        readback(c, row)
        rows.append(row)
    with (out / "verified.csv").open("x") as f:
        writer = csv.DictWriter(f, fieldnames=dict.fromkeys(k for row in rows for k in row))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]).resolve())
