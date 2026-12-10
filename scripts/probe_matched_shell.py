"""Use the qualified common glucose parent; distinguish metal donors from neighbors."""

import json
import math
import sys
from pathlib import Path

from scripts.chemical_reconstruction_geometry_comparison import topology
from scripts.probe_matched_coverage import declare, finish
from scripts.probe_public_branch_panel import ARCHIVE, ROOT, key, records, xyz
from scripts.readback_matched_coverage import links


def main(out):
    out.mkdir()
    cases = []
    core = ROOT / "tmp/paired-coverage-context-01/parents"
    sources = ARCHIVE / "real-complex-prepare-01"
    for pdb_id, components in (("2GBP", ("BGC", "CA")), ("1CA2", ("ZN",))):
        seed = core / pdb_id / "seed/chemical"
        flags = json.loads((seed / "execution.json").read_bytes())["command"]
        flags = flags[flags.index("--observed-fragments") + 1 :]
        xml = list(map(str, sorted(seed.glob("*.reconstruction-*/run/accepted/*.xml"))))
        p = (
            ROOT / "tmp/paired-coverage-ligand-02/parents" / pdb_id / "parent.pdb"
            if pdb_id == "2GBP"
            else core / pdb_id / "parent.pdb"
        )
        raw = p.read_bytes()
        if pdb_id == "2GBP":
            # The automatic legacy route retained the glucose heavy graph, but
            # emitted the documented 0GB/ROH residue names. Verify separately.
            legacy = ROOT / "tmp/paired-coverage-legacy-parent-routes/2GBP-auto"
            assert (legacy / "parent.pdb").read_bytes() == raw
            ref = topology(str(p))
            parsed = topology(str(legacy / "legacy/prepared.pdb"))
            sugar = {key(l) for l in records(raw) if l[17:20] == b"BGC"}
            assert all(
                ref[0][k] == parsed[0][k]
                and {v for v in ref[2][k] if ref[1][v] != "H"}
                == {v for v in parsed[2][k] if parsed[1][v] != "H"}
                for k in sugar
            )
        deposited = {
            key(l): xyz(l) for l in records((sources / f"sources/{pdb_id}.pdb").read_bytes())
        }
        rows = records(raw)
        for comp in components:
            metal = comp in ("CA", "ZN")
            lig = [
                l
                for l in rows
                if l.startswith(b"HETATM")
                and l[17:20].decode().strip() == comp
                and l[76:78].strip() != b"H"
            ]
            options = []
            for l in rows:
                k = key(l)
                if (
                    not l.startswith(b"ATOM")
                    or k[3] in ("N", "CA", "C", "O", "OXT", "CB")
                    or deposited.get(k) != xyz(l)
                ):
                    continue
                ne = min(lig, key=lambda x: math.dist(xyz(l), xyz(x)))
                d = math.dist(xyz(l), xyz(ne))
                edge = tuple(sorted((k, key(ne))))
                depth = (
                    "organic"
                    if not metal
                    else ("donor" if edge in links(raw) else "metal-neighbor")
                )
                if (not metal and d > 4) or (
                    depth == "metal-neighbor" and (d > 7 or l[17:20] == b"HIS")
                ):
                    continue
                if pdb_id == "1CA2" and depth == "donor":
                    continue
                options.append((d, k, key(ne), depth, l[17:20].decode()))
            seen = {}
            for _, k, target, depth, res in sorted(options):
                group = seen.setdefault(depth, set())
                if k[:3] in group or len(group) >= 2:
                    continue
                cases.append(
                    declare(
                        out,
                        p,
                        "context",
                        depth,
                        {k[:3]: [k[3]]},
                        flags=flags + (["--damaged-his-hip"] if res == "HIS" else []),
                        contact=(k, target),
                        xml=xml,
                        suffix="-" + comp,
                    )
                )
                group.add(k[:3])
    finish(out, cases)


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
