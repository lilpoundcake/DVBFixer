"""Reconcile frozen shortlists and three post-prepare H treatments."""

import json
import math
import sys
from pathlib import Path

from dvbfixer.ffutils.dat import DatRecord
from scripts.joint_arg_relax import PANELS, admitted, inputs
from scripts.trial_arg_combined import checked
from scripts.trial_summary import read
from scripts.trial_transfer import write


def verify_pick(reference, joint):
    a, b = reference["attempts"], joint["attempts"]
    if len(a) != 5 or len({x["index"] for x in a}) != 5:
        raise ValueError("invalid reference shortlist")
    for x, y in zip(a, b, strict=True):
        if x["index"] != y["index"] or not math.isclose(x["radial"], y["radial"], abs_tol=1e-10):
            raise ValueError("changed shortlist")
        if y["issues"]:
            if "score" in y:
                raise ValueError("scored failed start")
        elif y["score"] != y["radial"] - 4 * y["after"]:
            raise ValueError("score mismatch")
    best = max((x for x in b if not x["issues"]), key=lambda x: x["score"], default=None)
    if joint["index"] != (best["index"] if best else ""):
        raise ValueError("selection mismatch")


def collect(panel, folder):
    root = Path(folder)
    for name, digest in json.loads((root / "freeze.json").read_bytes()).items():
        checked(root / name, digest)
    control = Path("tmp") / PANELS[panel][0]
    prior = control / ("trace.json" if panel == "six" else "blind.json")
    groups = [
        [r for r in json.loads(prior.read_bytes()) if r.get("method", "radial") == "radial"],
        json.loads((root / "trace.json").read_bytes()),
        read(root / "reconciled.csv"),
        json.loads((root / "results.json").read_bytes()),
    ]
    expected = list(inputs(panel))
    maps = [{x["source_sha"]: x for x in g} for g in groups]
    for g, m in zip(groups, maps, strict=True):
        if len(m) != len(g) or set(m) != {r["source_sha"] for r, _, _ in expected}:
            raise ValueError("panel coverage")
    for old, c, _ in expected:
        d = old["source_sha"]
        ref, log, row, opt = (m[d] for m in maps)
        verify_pick(ref, log)
        if any(x["case"] != old["case"] for x in (ref, log, row, opt)):
            raise ValueError("mask changed")
        if log["index"] != row["index"] or row["index"] != opt["index"]:
            raise ValueError("readback changed")
        row.update(
            panel=panel,
            prior_index=ref["index"],
            prior_sym=old["sym_rmsd"],
            prior_quality=int(
                not old["after_failed"] and old["after_site"] == "1" and old["after_wide"] == "0"
            ),
        )
        row["attempts"] = ";".join(
            f"{x['index']}:{','.join(x['issues']) or 'pass'}" for x in log["attempts"]
        )
        if row.get("pdb_sha"):
            p = root / "optimized" / d / "prepared.pdb"
            checked(p.with_suffix(".dat"), row["dat_sha"])
            admitted(
                checked(p, opt["optimized_sha"]),
                checked(c["input"], d),
                c["targets"][0],
                DatRecord.load(p.with_suffix(".dat")),
            )
            row.update(
                opt_sha=opt["optimized_sha"],
                opt_failed=";".join(opt["failed"]),
                opt_site=int(opt["site"]),
                opt_plane=opt["metrics"]["side_NH_plane_max_A"],
                opt_wide=opt["expanded"],
                opt_quality=int(opt["passed"]),
            )
        yield row


if __name__ == "__main__":
    out, *folders = sys.argv[1:]
    write(Path(out), [r for p, f in zip(PANELS, folders, strict=True) for r in collect(p, f)])
