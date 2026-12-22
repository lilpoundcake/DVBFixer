"""Post hoc Probe-only cross-check: put each selected site in control surroundings."""

import subprocess
import sys
from pathlib import Path

from scripts.arg_medoid import write
from scripts.arg_split_report import inputs
from scripts.dec22_audit import expanded
from scripts.pilot_arg_h import NAMES
from scripts.pilot_arg_probe import audit
from scripts.probe_grid_strict import inventory
from scripts.shortlist_all import panel
from scripts.shortlist_trial import old


def replace(base, other, keys):
    a, b = inventory(base), inventory(other)
    if len(keys) != 17 or not keys <= a.keys() or not keys <= b.keys():
        raise ValueError("site coverage")
    changes = {}
    for k in keys:
        x, y = a[k], b[k]
        if x[12:27] != y[12:27] or x[76:78] != y[76:78]:
            raise ValueError("site identity")
        changes[x.rstrip(b"\r\n")] = y[30:54]
    lines = base.splitlines(keepends=True)
    for i, line in enumerate(lines):
        key = line.rstrip(b"\r\n")
        if key in changes:
            lines[i] = line[:30] + changes.pop(key) + line[54:]
    if changes:
        raise ValueError("incomplete exchange")
    return b"".join(lines)


def run(root, split, replay, variant="fixed"):
    if variant not in ("fixed", "distal", "proximal"):
        raise ValueError("variant")
    if subprocess.check_output([panel.PROBE, "-version"], text=True).strip() != "probe.2.18.211005":
        raise ValueError("version")
    paths = {
        "old": Path("tmp/shortlist-all-01"),
        "joint": Path("tmp/arg-soft-readback-01"),
        "0": split / "0",
        "1": split / "1",
        "extra": replay / "extra",
    }
    root.mkdir()
    sites = {}
    for arm, _, r, origin in inputs():
        if arm in ("control", variant):
            p = paths[origin] / "analytical" / r["pdb_sha"] / "prepared.pdb"
            sites[arm, r["source_sha"]] = r, old.checked(p, r["after_sha"])
    rows = []
    for c, _, site in old.masks():
        d = c["source_sha"]
        a, base = sites["control", d]
        b, other = sites[variant, d]
        target = c["targets"][0]
        keys = {(*site, n) for n in set(target["names"]) | NAMES}
        prefix = root / d
        path = root / f"{d}-cross.pdb"
        path.write_bytes(replace(base, other, keys))
        counts = audit(panel.PROBE, path, target, prefix)
        crossed = expanded(prefix, site, counts["local"])
        rows.append(
            dict(
                case=c["label"],
                source_sha=d,
                control=a["after_wide"],
                variant=variant,
                original=b["after_wide"],
                in_control=crossed,
            )
        )
    write(root / "contacts.csv", rows)


if __name__ == "__main__":
    run(*(Path(x) for x in sys.argv[1:4]), *sys.argv[4:])
