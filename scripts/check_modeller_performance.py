"""Recheck retained model outputs and report median cost and held-out Cα RMSD."""

import argparse
import hashlib
import json
import math
import statistics
from pathlib import Path

import numpy as np
from Bio.PDB import PDBParser, Superimposer

FIXTURES = Path(__file__).resolve().parents[1] / "tests/fixtures/protein_context"


def _ca(path: Path):
    structure = PDBParser(QUIET=True).get_structure("model", path)
    return {(r.id[1], r.id[2], r.resname): r["CA"] for r in structure[0]["A"]
            if r.id[0] == " " and "CA" in r}


def held_out_rmsd(reference: Path, model: Path) -> float:
    """Fit on observed chain A only; A10–13 are withheld by the benchmark."""
    truth, candidate = _ca(reference), _ca(model)
    target = [key for key in truth if 10 <= key[0] <= 13]
    anchors = [key for key in truth if key not in target]
    if len(target) != 4 or len(anchors) < 3 or not truth.keys() <= candidate.keys():
        raise ValueError(f"missing Cα or unexpected chain A identity: {model}")
    fit = Superimposer()
    fit.set_atoms([truth[k] for k in anchors], [candidate[k] for k in anchors])
    fit.apply([candidate[k] for k in target])
    distances = [truth[k] - candidate[k] for k in target]
    return float(np.sqrt(np.mean(np.square(distances))))


def analyze(root: Path, max_serial_ratio: float | None = None, *, check_all_ranks: bool = False):
    summary = json.loads((root / "summary.json").read_text())
    failures = list(summary["failures"])
    runs = summary["runs"]
    if not runs:
        raise ValueError("empty benchmark")
    cases = {}
    for case in sorted({run["case"] for run in runs}):
        if case not in {"1TIM", "1UBQ", "1FR2"}:
            raise ValueError(f"unknown benchmark input: {case}")
        rows = [r for r in runs if r["case"] == case]
        if len({r["source_sha256"] for r in rows}) != 1:
            raise ValueError(f"{case}: input changed")
        arms = cases[case] = {}
        repeats = sum(r["arm"] == "baseline" for r in rows)
        if not repeats:
            raise ValueError(f"{case}: missing baseline")
        for arm in ("baseline", "serial", "parallel"):
            group = sorted((r for r in rows if r["arm"] == arm), key=lambda r: r["repeat"])
            if [r["repeat"] for r in group] != list(range(repeats)):
                raise ValueError(f"{case}: incomplete {arm} samples")
            for record in group:
                folder = root / f"{case}-{arm}-{record['repeat']}"
                for rank in range(1, 5):
                    for ext in ("pdb", "dat"):
                        name = f"result_{rank}.{ext}"
                        if hashlib.sha256((folder / name).read_bytes()).hexdigest() != record["hashes"][name]:
                            raise ValueError(f"changed output: {folder / name}")
            metrics = arms[arm] = {
                key: statistics.median(r[key] for r in group)
                for key in ("wall_s", "peak_tree_rss_mib")
            }
            reports = group[0]["diagnostics"]
            if len(reports) != 4:
                raise ValueError(f"{case}-{arm}: expected four diagnostic reports")
            metrics["diagnostics_by_rank"] = [d["summary"] for d in reports]
            for rank, report in enumerate(reports, 1):
                errors = report["summary"]["ERROR"]
                if errors and (check_all_ranks or rank == 1):
                    failures.append(f"{case}-{arm} rank {rank}: {errors} diagnostic errors")
            if case != "1FR2":
                metrics["held_out_ca_rmsd_by_rank"] = [
                    held_out_rmsd(FIXTURES / f"{case}.pdb", root / f"{case}-{arm}-0/result_{rank}.pdb")
                    for rank in range(1, 5)
                ]
        ratio = arms["serial"]["wall_s"] / arms["baseline"]["wall_s"]
        if max_serial_ratio is not None and ratio > max_serial_ratio:
            failures.append(f"{case}: serial time ratio {ratio:.3f} exceeds {max_serial_ratio}")
    return {"revisions": summary["revisions"], "cases": cases, "failures": failures}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--max-serial-ratio", type=float, help="Maximum candidate/baseline median elapsed time")
    parser.add_argument("--check-all-ranks", action="store_true",
                        help="Fail on diagnostic errors in any saved candidate (default: winners only)")
    args = parser.parse_args()
    if args.max_serial_ratio is not None and not (0 < args.max_serial_ratio < math.inf):
        parser.error("--max-serial-ratio must be finite and positive")
    result = analyze(args.directory, args.max_serial_ratio, check_all_ranks=args.check_all_ranks)
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(int(bool(result["failures"])))
