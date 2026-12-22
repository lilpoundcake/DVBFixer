"""Retrospective conservative H replacement on the frozen transfer panel."""

import json
import sys
from pathlib import Path

from dvbfixer.ffutils.dat import DatRecord
from scripts.chemical_reconstruction_geometry_comparison import audit, topology
from scripts.dec22_audit import path_for
from scripts.dec22_transfer import verify_freeze
from scripts.pilot_arg_crosscheck import repair
from scripts.pilot_arg_h import NAMES
from scripts.pilot_h_audit import audit as site_check
from scripts.probe_grid_strict import sha
from scripts.probe_variant_ownership import with_declared_names
from scripts.trial_arg_combined import checked
from scripts.trial_summary import read
from scripts.trial_transfer import write

ROOT = Path("tmp/dec22-transfer-01")
TABLE = Path("docs/research/local-transfer-2026-12-22.csv")


def decide(initial_ok, trial_ok, contacts):
    """Keep passing sites. Only replace H if the new site passes with no severe pairs."""
    if initial_ok:
        return "keep"
    if not trial_ok or contacts:
        return "unresolved"
    return "replace"


def inspect(root, row, site):
    original = path_for(root, row)
    trial = root / "analytical" / row["pdb_sha"] / "prepared.pdb"
    raw = checked(original, row["pdb_sha"])
    for path in (original, trial):
        checked(path.with_suffix(".dat"), row["dat_sha"])
    record = DatRecord.load(original.with_suffix(".dat"))
    if row["method"] == "legacy":
        _, record = with_declared_names(raw, record)
    if repair(raw, record, site) != checked(trial, row["after_sha"]):
        raise ValueError("unexpected analytical coordinates")
    xyz, elements, graph = topology(str(trial))
    if topology(str(original))[1:] != (elements, graph):
        raise ValueError("changed connectivity")
    contacts = []
    audit(
        str(trial), "ARG", "ARG", site, {n: xyz[*site, n] for n in NAMES}, contact_details=contacts
    )
    pairs = {tuple(sorted((c["target"], c["partner"]))) for c in contacts}
    before, after = [bool(site_check(p, site)["site_pass"]) for p in (original, trial)]
    action = decide(not row["failed"] and before, not row["after_failed"] and after, pairs)
    return dict(
        action=action,
        severe=len(pairs),
        chosen_sha=row["after_sha"] if action == "replace" else row["pdb_sha"],
    )


def freeze(dest):
    verify_freeze(ROOT)
    grid = json.loads((ROOT / "grid.json").read_bytes())
    dest.mkdir()
    rows = []
    cache = {}
    fields = "case method index source_sha pdb_sha dat_sha after_sha failed after_failed".split()
    for raw in read(TABLE):
        row = {k: raw[k] for k in fields}
        if not row["pdb_sha"]:
            rows.append(dict(row, action="unpublished"))
            continue
        case = grid[row["source_sha"]]["case"]
        (target,) = case["targets"]
        site = tuple(target["site"])
        key = (
            row["pdb_sha"],
            row["dat_sha"],
            row["after_sha"],
            row["failed"],
            row["after_failed"],
            row["source_sha"],
            site,
        )
        if key not in cache:
            cache[key] = inspect(ROOT, row, site)
        rows.append(dict(row, **cache[key]))
    write(dest / "choices.csv", rows)
    (dest / "manifest.json").write_text(
        json.dumps(
            {
                "choices": sha((dest / "choices.csv").read_bytes()),
                "table": sha(TABLE.read_bytes()),
                "script": sha(Path(__file__).read_bytes()),
            }
        )
    )


def score(dest, out):
    manifest = json.loads((dest / "manifest.json").read_bytes())
    for path, key in (
        (TABLE, "table"),
        (dest / "choices.csv", "choices"),
        (Path(__file__), "script"),
    ):
        checked(path, manifest[key])
    results = []
    for choice, r in zip(read(dest / "choices.csv"), read(TABLE), strict=True):
        if any(choice[k] != r[k] for k in ("method", "source_sha", "pdb_sha", "after_sha")):
            raise ValueError("changed choice")
        row = {k: choice[k] for k in ("case", "method", "action", "severe", "chosen_sha")}
        if r["pdb_sha"]:
            initial = not r["failed"] and r["before_site"] == "1" and r["wide"] == "0"
            analytic = not r["after_failed"] and r["after_site"] == "1" and r["after_wide"] == "0"
            replace = choice["action"] == "replace"
            row.update(
                initial=int(initial),
                analytic=int(analytic),
                selected=int(analytic if replace else initial),
                broad=int(not r["after_failed" if replace else "failed"]),
                pairs=r["after_wide" if replace else "wide"],
                sym_rmsd=r["sym_rmsd"],
            )
        results.append(row)
    write(out, results)


if __name__ == "__main__":
    if sys.argv[1] == "freeze":
        freeze(Path(sys.argv[2]))
    elif sys.argv[1] == "score":
        score(Path(sys.argv[2]), Path(sys.argv[3]))
