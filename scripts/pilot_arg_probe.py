"""Nuclear Probe audit of saved ARG choices, excluding water and crystal mates."""

import csv
import gzip
import json
import math
import subprocess
import sys
from pathlib import Path

from dvbfixer.ffutils.variants import VARIANT_TO_PARENT
from scripts.chemical_reconstruction_geometry_comparison import topology
from scripts.probe_grid_strict import inventory, sha


def severe(text, atoms):
    pairs = {}
    if not text.strip():
        raise ValueError("empty Probe output")
    for line in text.splitlines():
        fields = line.split(":")
        kind, gap = fields[2], float(fields[6])
        if (
            len(fields) != 20
            or fields[1] != "1->1"
            or int(fields[5]) <= 0
            or kind not in {"bo", "so", "hb", "wc", "cc"}
            or not math.isfinite(gap)
        ):
            raise ValueError("unexpected Probe output")
        pair = []
        for token in fields[3:5]:
            k = tuple(token[a:b].strip() for a, b in ((0, 2), (2, 6), (6, 7), (11, 15)))
            if len(token) != 16 or atoms[k][17:20] != token[7:10]:
                raise ValueError("Probe identity mismatch")
            pair.append(k)
        if pair[0] == pair[1]:
            raise ValueError("self contact")
        record = pairs.setdefault(tuple(sorted(pair)), {})
        record[kind] = min(gap, record.get(kind, math.inf))
    return {
        pair
        for pair, v in pairs.items()
        if "hb" not in v and min(v.get("bo", 0), v.get("so", 0)) <= -0.4
    }


def audit(probe, path, target, out):
    mask = {(*target["site"], n) for n in target["names"]}
    _, elements, graph = topology(str(path))
    attached = {h for k in mask for h in graph[k] if elements[h] == "H"}
    atoms = {}
    for k, line in inventory(path.read_bytes()).items():
        text = line.decode("ascii").rstrip("\r\n")
        name = text[17:20]
        if name != "HOH":
            atoms[k] = text[:17] + VARIANT_TO_PARENT.get(name, name) + text[20:]
    inp = out.with_suffix(".pdb")
    inp.write_text("\n".join(atoms.values()) + "\nEND\n")
    result = subprocess.run(
        [
            probe,
            "-nuclear",
            "-unformated",
            "-condensed",
            "-Q",
            "-mc",
            "-het",
            "-nowaters",
            "-self",
            "ALL",
            inp,
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    if "ERROR" in result.stderr.upper():
        raise ValueError(result.stderr)
    with gzip.open(out.with_suffix(".txt.gz"), "wt") as stream:
        stream.write(result.stdout)
    pairs = severe(result.stdout, atoms)
    return dict(local=sum(bool((mask | attached).intersection(p)) for p in pairs), total=len(pairs))


def main(root, probe, tables):
    if subprocess.check_output([probe, "-version"], text=True).strip() != "probe.2.18.211005":
        raise ValueError("expected pinned Probe")
    grid = json.loads((root / "grid.json").read_bytes())
    out = root / "probe"
    out.mkdir()
    cache = {}
    results = []
    for table in tables:
        with table.open() as stream:
            for row in csv.DictReader(stream):
                digest = row.get("pdb_sha")
                if not digest:
                    continue
                path = root / row["case"] / row["index"] / "shared-heavy/prepared.pdb"
                if sha(path.read_bytes()) != digest:
                    raise ValueError("changed preparation")
                (target,) = grid[row["source_sha"]]["case"]["targets"]
                if digest not in cache:
                    cache[digest] = audit(probe, path, target, out / digest)
                results.append(dict(row, **cache[digest]))
    with (out / "contacts.csv").open("x") as stream:
        w = csv.DictWriter(
            stream, fieldnames=dict.fromkeys(k for r in results for k in r), lineterminator="\n"
        )
        w.writeheader()
        w.writerows(results)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]), list(map(Path, sys.argv[3:])))
