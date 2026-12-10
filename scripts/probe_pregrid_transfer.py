"""Retry every unpublished shared mask; report eligibility separately from publication."""
import csv
import json
import subprocess
import sys
from pathlib import Path

from scripts.probe_matched_coverage import evaluate
from scripts.probe_public_branch_panel import sha
from scripts.readback_matched_coverage import readback


def main(panel, out):
    out.mkdir()
    cases = json.loads((panel / "plan.json").read_bytes())
    paired = list(csv.DictReader((panel / "verified.csv").open()))
    originals = {r["case"]: r for r in paired if r["arm"] == "shared-heavy"}
    for case in cases:
        if originals[case["label"]]["published"] == "True":
            continue
        folder = out / case["label"]
        trial = folder / "pregrid"
        trial.mkdir(parents=True)
        source = Path(case["input"]).read_bytes()
        if sha(source) != case["source_sha"]:
            raise ValueError("mask changed since parent qualification")
        dest = folder / "input.pdb"
        dest.write_bytes(source)
        case["input"] = str(dest)
        with (trial / "run.log").open("w") as log:
            result = subprocess.run([sys.executable, "-m", "scripts.probe_pregrid_rescue", str(dest),
                                     str(trial / "prepared.pdb")], stdout=log, stderr=subprocess.STDOUT)
        published = (trial / "prepared.pdb").exists()
        if (result.returncode == 0) != published or published != (trial / "prepared.dat").exists():
            raise ValueError(f"{case['label']}: inconsistent retry publication")
    for case in cases:
        previous = originals[case["label"]]
        if previous["published"] == "True":
            paired.append(dict(previous, arm="pregrid", decision="not retried: shared published"))
            continue
        row = {k: str(v) for k, v in evaluate(case, "pregrid").items()}
        readback(case, row)
        grids = list((out / case["label"] / "pregrid").glob("*shared*/*heavy*/pregrid-*.json"))
        row["decision"] = "eligible: grid executed" if grids else "retry did not enter separation grid"
        paired.append(row)
    with (out / "verified.csv").open("x") as stream:
        writer = csv.DictWriter(stream, fieldnames=dict.fromkeys(k for row in paired for k in row), lineterminator="\n")
        writer.writeheader()
        writer.writerows(paired)


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
