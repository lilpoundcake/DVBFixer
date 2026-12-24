"""Compare direct PIR placement with align2d in isolated licensed MODELLER runs.

Run `python scripts/benchmark_modeller_alignment.py tmp/new-benchmark` from
the checkout. Retains inputs, outputs, timings and logs for both arms.
"""

import argparse
import json
import os
import re
import statistics
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIXTURES = ROOT / "tests" / "fixtures"


def prepare(case: str, root: Path) -> Path:
    if case == "1FR2":
        return FIXTURES / "regressions" / "1FR2.pdb"
    source = FIXTURES / "protein_context" / f"{case}.pdb"
    lines = [
        line for line in source.read_text().splitlines(True)
        if line.startswith(("SEQRES", "ATOM  ", "TER "))
        and not (line.startswith("ATOM  ") and line[21] == "A" and 10 <= int(line[22:26]) <= 13)
    ]
    target = root / source.name
    target.write_text("".join(lines) + "END\n")
    return target


def run(source: Path, folder: Path, control: bool) -> float:
    folder.mkdir()
    code = "from dvbfixer.model import modeller_run as m;"
    if control:
        code += "m._direct_placements=lambda *args:None;"
    code += "from dvbfixer.cli import main;main()"
    with (folder / "run.log").open("w") as log:
        subprocess.run(
            [sys.executable, "-c", code, "model", str(source), "-o", "result.pdb",
             "--keep-workdir", "--timings-json", "timings.json"],
            cwd=folder, stdout=log, stderr=subprocess.STDOUT, check=True,
            env=dict(os.environ, PYTHONPATH=str(ROOT / "src"), TMPDIR=str(folder)),
        )
    report = json.loads((folder / "timings.json").read_text())
    if any(row["name"] == "modeller.align2d" for row in report["stages"]) != control:
        raise RuntimeError(f"Unexpected alignment path: {folder}")
    return report["total_seconds"]


def evidence(folder: Path) -> tuple[bytes, bytes, str, list[str]]:
    pir = next(folder.glob("dvbfixer_model*/alignment.pir")).read_text()
    scores = [line for line in (folder / "run.log").read_text().splitlines()
              if line.startswith("target.B")]
    if len(scores) != 3:
        raise RuntimeError(f"Expected one initial and two loop scores: {folder}")
    return ((folder / "result.pdb").read_bytes(), (folder / "result.dat").read_bytes(),
            re.sub(r"dvbfixer_conect_\w+", "SOURCE", pir), scores)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--case", choices=["1UBQ", "1FR2", "1TIM"])
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats must be positive")
    root = args.directory.resolve()
    root.mkdir(parents=True)
    for case in [args.case] if args.case else ["1UBQ", "1FR2", "1TIM"]:
        source = prepare(case, root)
        times: dict[str, list[float]] = {"control": [], "direct": []}
        reference = None
        for i in range(args.repeats):
            for arm in reversed(times) if i % 2 else times:
                folder = root / f"{case}-{arm}-{i}"
                times[arm].append(run(source, folder, arm == "control"))
                result = evidence(folder)
                if reference is not None and result != reference:
                    raise RuntimeError(f"PDB, DAT, PIR or score mismatch: {folder}")
                reference = result
        print(case, {arm: statistics.median(values) for arm, values in times.items()}, flush=True)


if __name__ == "__main__":
    main()
