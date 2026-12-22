"""Private four-parent native context control. Freeze before readback."""

import json
import math
import sys
from pathlib import Path
from unittest.mock import patch

from openmm.app import ForceField

from scripts.chemical_reconstruction_geometry_comparison import topology
from scripts.light_arg_seed import light, search
from scripts.probe_crystal_colony import xray_cell
from scripts.probe_grid_strict import inventory, sha, xyz
from scripts.probe_public_branch_panel import key
from scripts.trial_transfer import validate_frame, write

ROOT = Path("tmp/ccd-native-01")
PARENTS = {
    "1CTF": "221edaf103459834669b465ed9339f2fe9c10d3be9f78b5f6a1680566b8bf1b2",
    "1CA2": "9e149686e3aed88682137bbbe22f13e5973ea97aae4c9c95dec8d96c924b25c3",
    "1STP": "0397c793892cf35d88c0d41bf1aec9957ed14a375a6c7b66202489bd5b9c4593",
    "2GBP": "9c9956aca9614ca42c17d753765e85f81c10976f11e6e10dbd8291533af905c6",
}
NAMES = set(light.NAMES)
FULL = NAMES | {"N", "CA", "C", "O", "CB"}


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def archive(label):
    group = "context-01" if label in ("1CTF", "1CA2") else "ligand-02"
    return Path("tmp/paired-coverage-" + group) / "parents" / label


def qualify(label, row):
    folder = archive(label)
    data = (folder / "parent.pdb").read_bytes()
    (decision,) = folder.glob("chemical/*.reconstruction-*/run/decision.json")
    report = json.loads(decision.read_bytes())
    checks = json.loads((folder / "parent-check.json").read_bytes())
    execution = json.loads((folder / "chemical/execution.json").read_bytes())
    require(
        sha(data)
        == PARENTS[label]
        == report["heavy_stage"]["source_sha256"]
        == report["source_sha256"],
        "parent SHA mismatch",
    )
    chemical = checks["chemical"]
    require(
        report["status"] == "accepted"
        and execution["rc"] == 0
        and chemical.get("heavy_fixed") is True
        and chemical["particles"] > 0,
        "whole parent refused",
    )
    row.update(
        particles=chemical["particles"],
        legacy="pass" if checks["legacy"].get("heavy_fixed") else "refused",
    )
    require(xray_cell(data), "missing X-ray frame")
    validate_frame(data)
    seed = Path("tmp/paired-coverage-context-01/parents") / label / "seed"
    original = (seed / "input.pdb").read_bytes()
    (record,) = seed.glob("chemical/*.reconstruction-*/run/decision.json")
    require(
        sha(original) == json.loads(record.read_bytes())["heavy_stage"]["source_sha256"],
        "seed SHA mismatch",
    )
    return data, original


def context(atoms):
    return [
        l
        for l in atoms.values()
        if l.startswith(b"HETATM")
        and l[17:20].strip() not in {b"HOH", b"DOD", b"WAT"}
        and l[76:78].strip() not in {b"H", b"D"}
    ]


def graph(path):
    data = path.read_bytes()
    atoms = inventory(data)
    ids = {int(l[6:11]) for l in atoms.values()}
    require(len(ids) == len(atoms), "duplicate serial")
    for l in data.splitlines():
        if l.startswith(b"CONECT"):
            refs = [int(l[i : i + 5]) for i in range(6, len(l.rstrip()), 5)]
            require(len(refs) > 1 and set(refs) <= ids, "dangling CONECT")
    adj = topology(str(path))[2]
    require(adj.keys() == atoms.keys(), "graph identity mismatch")
    return adj


def select(data, original, adj, row):
    atoms, observed = inventory(data), inventory(original)
    nearby = context(atoms)
    row.update(
        nonwater=len(nearby),
        waters=sum(l[17:20] == b"HOH" for l in atoms.values()),
        conect=sum(l.startswith(b"CONECT") for l in data.splitlines()),
        internal=0,
    )
    require(nearby, "no nonwater context")
    for site in dict.fromkeys(
        k[:3] for k, l in atoms.items() if l.startswith(b"ATOM  ") and l[17:20] == b"ARG"
    ):
        keys = {(*site, n) for n in FULL}
        if {k for k in atoms if k[:3] == site} != keys or not keys <= observed.keys():
            continue
        if not all(
            l.startswith(b"ATOM  ") and l[16:20] == b" ARG" and float(l[54:60]) == 1
            for k in keys
            for l in (atoms[k], observed[k])
        ):
            continue
        if not all(
            any(
                k[0] == site[0]
                and k[:3] != site
                and k[-1] == other
                and math.dist(xyz(atoms[k]), xyz(atoms[*site, n])) <= 1.8
                for k in adj[*site, n]
            )
            for n, other in (("N", "C"), ("C", "N"))
        ):
            continue
        row["internal"] += 1
        if any(math.dist(xyz(atoms[*site, "CB"]), xyz(l)) <= 8 for l in nearby):
            return site
    raise ValueError(
        "no eligible internal ARG within 8 A"
        if row["internal"]
        else "no fully observed internal ARG"
    )


def strip(data, mask):
    return b"".join(
        l for l in data.splitlines(True) if not (l.startswith(b"ATOM  ") and key(l) in mask)
    )


def run(label, row):
    data, original = qualify(label, row)
    adj = graph(archive(label) / "parent.pdb")
    site = select(data, original, adj, row)
    row["site"] = site
    mask = {(*site, n) for n in NAMES}
    folder = ROOT / label
    folder.mkdir()
    source = strip(data, mask)
    path = folder / "mask.pdb"
    path.write_bytes(source)
    fixed = {k: v - mask for k, v in adj.items() if k not in mask}
    require(graph(path) == fixed, "mask observation graph")
    row.update(mask_sha=sha(source))
    with patch.object(ForceField, "createSystem", side_effect=AssertionError("parameterization")):
        attempts, best, output = search(source, site, folder / "starts")
    (folder / "attempts.json").write_text(json.dumps(attempts, allow_nan=False))
    require(best is not None, "all starts refused")
    winner = folder / "winner.pdb"
    winner.write_bytes(output)
    require(strip(output, mask) == source and graph(winner) == adj, "winner records or graph")
    row.update(index=best["index"], winner_sha=sha(output))


def freeze():
    rows = []
    for label, digest in PARENTS.items():
        row = dict(parent=label, parent_sha=digest, refusal="")
        rows.append(row)
        try:
            run(label, row)
        except (ValueError, KeyError) as exc:
            row["refusal"] = f"{type(exc).__name__}: {exc}"
        print(row)
    with (ROOT / "outcomes.json").open("x") as stream:
        json.dump(rows, stream)
    files = sorted(p for p in ROOT.rglob("*") if p.is_file())
    with (ROOT / "freeze.json").open("x") as stream:
        json.dump({str(p): sha(p.read_bytes()) for p in files}, stream, indent=2)


def metrics(native, fitted, site):
    nearby = context(native)

    def distance(atoms, names):
        return min(math.dist(xyz(atoms[*site, n]), xyz(l)) for n in names for l in nearby)

    def rms(mapping):
        return math.sqrt(
            math.fsum(
                math.dist(xyz(native[*site, n]), xyz(fitted[*site, mapping.get(n, n)])) ** 2
                for n in NAMES
            )
            / 6
        )

    exact = rms({})
    return dict(
        cb_A=distance(native, ["CB"]),
        native_A=distance(native, NAMES),
        winner_A=distance(fitted, NAMES),
        rmsd_A=exact,
        symmetric_A=min(exact, rms({"NH1": "NH2", "NH2": "NH1"})),
    )


def readback():
    for path, digest in json.loads((ROOT / "freeze.json").read_bytes()).items():
        require(sha(Path(path).read_bytes()) == digest, "changed frozen evidence")
    rows = json.loads((ROOT / "outcomes.json").read_bytes())
    for row in rows:
        if row["refusal"]:
            continue
        label = row["parent"]
        site = tuple(row["site"])
        data, original = qualify(label, row)
        native, seed = inventory(data), inventory(original)
        output = (ROOT / label / "winner.pdb").read_bytes()
        require(sha(output) == row["winner_sha"], "winner SHA")
        fitted = inventory(output)
        require(
            all(xyz(native[*site, n]) == xyz(seed[*site, n]) for n in FULL),
            "target differs from deposit",
        )

        require(
            all(xyz(l) == xyz(seed[key(l)]) for l in context(native)),
            "nonwater context differs from deposit",
        )
        row.update(metrics(native, fitted, site))
    write(ROOT / "results.csv", rows)


if __name__ == "__main__":
    {"freeze": freeze, "readback": readback}[sys.argv[1]]()
