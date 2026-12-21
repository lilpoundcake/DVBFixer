"""Rebuild only generated ARG side-chain H on each distinct prepared proposal."""

import csv
import json
import sys
from pathlib import Path

from dvbfixer.ffutils.dat import DatRecord
from scripts.chemical_reconstruction_geometry_comparison import topology
from scripts.pilot_arg_h import NAMES, rewrite
from scripts.pilot_arg_probe import audit as probe_audit
from scripts.probe_grid_strict import hydrogen_bonds, image_gap, inventory, ownership, sha
from scripts.probe_h_ranked_rotamers import baseline_readback
from scripts.probe_variant_ownership import with_declared_names


def repair(raw, record, site):
    allowed = {(*site, n) for n in NAMES}
    if not ownership(raw, record) or not allowed <= record.added_keys():
        raise ValueError("unowned ARG hydrogen")
    result = rewrite(raw, site)
    if rewrite(result, site) != result:
        raise ValueError("non-idempotent ARG rewrite")
    before = inventory(raw)
    after = inventory(result)
    if before.keys() != after.keys() or any(before[k] != after[k] for k in before.keys() - allowed):
        raise ValueError("unexpected atom edits")
    return result


def main(root, probe):
    from scripts.pilot_h_audit import audit

    panels = json.loads((root / "grid.json").read_bytes())
    dest = root / "analytical"
    dest.mkdir()
    cache = {}
    rows = []
    with (root / "probe/contacts.csv").open() as f:
        for r in csv.DictReader(f):
            digest = r["pdb_sha"]
            if digest not in cache:
                case = panels[r["source_sha"]]["case"]
                (target,) = case["targets"]
                site = tuple(target["site"])
                path = root / r["case"] / r["index"] / "shared-heavy/prepared.pdb"
                raw = path.read_bytes()
                dat = path.with_suffix(".dat")
                source = Path(case["input"]).read_bytes()
                if (
                    sha(raw) != digest
                    or sha(dat.read_bytes()) != r["dat_sha"]
                    or sha(source) != r["source_sha"]
                ):
                    raise ValueError("changed input")
                record = DatRecord.load(dat)
                if r["method"] == "legacy":
                    _, record = with_declared_names(raw, record)
                result = repair(raw, record, site)
                out = dest / digest / "prepared.pdb"
                out.parent.mkdir()
                out.write_bytes(result)
                out.with_suffix(".dat").write_bytes(dat.read_bytes())
                if topology(str(path))[1:] != topology(str(out))[1:]:
                    raise ValueError("changed graph")
                before, after = (audit(p, site) for p in (path, out))
                checks = baseline_readback(out, source, target)
                checks["hydrogen_bonds"] = hydrogen_bonds(*topology(str(out)))
                checks["images"] = (
                    image_gap(source, result, {(*site, n) for n in target["names"]}) > 0
                )
                counts = probe_audit(probe, out, target, out.parent / "probe")
                cache[digest] = dict(
                    after_sha=sha(result),
                    before_site=int(before["site_pass"]),
                    after_site=int(after["site_pass"]),
                    before_plane=float(before["side_NH_plane_max_A"]),
                    after_plane=float(after["side_NH_plane_max_A"]),
                    after_local=counts["local"],
                    after_failed=";".join(k for k, v in checks.items() if not v),
                )
            rows.append(dict(r, **cache[digest]))
    with (dest / "paired.csv").open("x") as stream:
        w = csv.DictWriter(
            stream, fieldnames=dict.fromkeys(k for r in rows for k in r), lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
