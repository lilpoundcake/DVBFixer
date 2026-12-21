"""Sensitivity to parent names on added atoms; never change the sidecars."""

import csv
import sys
from copy import deepcopy
from pathlib import Path

from dvbfixer.ffutils.variants import VARIANT_TO_PARENT
from scripts.probe_grid_strict import DatRecord, inventory, ownership, sha


def with_declared_names(data, record):
    atoms = inventory(data)
    revised = deepcopy(record)
    count = 0
    for entry in revised.added_atoms:
        k = tuple(entry[field].strip() for field in ("chain", "resid", "icode", "atom"))
        actual = atoms.get(k, b"")[17:20].decode().strip()
        if (
            actual in VARIANT_TO_PARENT
            and entry["resname"] == VARIANT_TO_PARENT[actual]
            and (record.variant_overrides or {}).get(":".join(k[:3])) == actual
        ):
            entry["resname"] = actual
            count += 1
    return count, revised


def declared_names(data, record):
    count, revised = with_declared_names(data, record)
    return count, ownership(data, revised)


def main(out, roots):
    rows = []
    for root in roots:
        for path in sorted(root.glob("long-*/legacy/prepared.pdb")) + sorted(
            root.glob("double-*/legacy/prepared.pdb")
        ):
            data = path.read_bytes()
            dat = path.with_suffix(".dat")
            record = DatRecord.load(dat)
            count, ok = declared_names(data, record)
            rows.append(
                dict(
                    case=path.parent.parent.name,
                    pdb_sha=sha(data),
                    dat_sha=sha(dat.read_bytes()),
                    literal=ownership(data, record),
                    declared_parent_atoms=count,
                    variant_aware=ok,
                )
            )
    if len({r["case"] for r in rows}) != len(rows):
        raise ValueError("duplicate cases")
    with out.open("x") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main(Path(sys.argv[1]), list(map(Path, sys.argv[2:])))
