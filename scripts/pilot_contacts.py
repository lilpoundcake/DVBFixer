"""Single private ARG radial contact pilot. Run as python -m scripts.pilot_contacts."""

import csv
import json
from pathlib import Path

import numpy as np
from Bio.Align import PairwiseAligner
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist

from scripts.probe_arg_coverage import NAMES, errors, freeze, inventory
from scripts.probe_public_branch_panel import key, records, sha, xyz

OUT = Path("tmp/pilot-contacts-01")
PANELS = [
    ("holdout-dec21-new/panel", "crystal-holdout-01"),
    ("expanded-qual-x25/panel", "expanded-qual-x25/grid"),
    ("ab-grid-dec21/panel", "ab-grid-dec21/grid"),
]
POOLS = [
    "tmp/geometry-transfer-deposits",
    "tmp/geometry-rescue-sources",
    "tmp/h-fallback-sources",
    "tmp/paired-dec21-deposits",
    "tests/fixtures",
]
EDGES = [0, 2.6, 3.2, 3.6, 4.1, 4.6, 5, 7]
RULE = """Maximize sum of log radial enrichments over all clear grid poses;
ties lowest grid index. ARG CD/CG, CZ, NE/NH* vs C, N, backbone O, acidic O,
other O, S, water O outside target residue. Counts vs uniform volume at
5-7 A density, +5 to both counts. Beyond 5 A contributes zero.
Only unit occupancy blank-altloc atoms. No chi, H, ligands or crystal
contacts in potential; crystal veto remains. Observed ATOM sequences only:
reject whole deposit on exact shared 6-mer or local alignment score >=40
(match 2 mismatch -1 open -5 extend -1) vs masks or earlier training chains.
One representative per related chain within deposit. Conservative heuristic
may miss remote/fragmentary homology. Small local X-ray sample, correlated
contacts, no angular or solvent exposure correction, previously studied masks.
Selection only; no H or downstream acceptance test."""


def sequences(data):
    chains = {}
    for line in records(data):
        chain, num, code, name = key(line)
        if line.startswith(b"ATOM") and name == "CA":
            chains.setdefault(chain, {})[num, code] = seq1(line[17:20].decode())
    return {c: "".join(r.values()) for c, r in chains.items()}


def related(a, b):
    if a in b or b in a or any(a[i : i + 6] in b for i in range(len(a) - 5)):
        return True
    aligner = PairwiseAligner(
        mode="local", match_score=2, mismatch_score=-1, open_gap_score=-5, extend_gap_score=-1
    )
    return aligner.score(a, b) >= 40


def atoms(data):
    result = {}
    for line in records(data):
        if line[16:17] != b" " or float(line[54:60]) != 1:
            continue
        k = key(line)
        res, el = line[17:20], line[76:78].strip()
        if res == b"HOH" and el == b"O":
            kind = 6
        elif not line.startswith(b"ATOM") or el not in (b"C", b"N", b"O", b"S"):
            continue
        elif el == b"O":
            kind = 2 if k[-1] == "O" else 3 if res in (b"ASP", b"GLU") else 4
        else:
            kind = {b"C": 0, b"N": 1, b"S": 5}[el]
        if k in result:
            raise ValueError("duplicate atom")
        result[k] = (xyz(line), kind, res)
    return result


def features(points, env, site):
    context = [(p, t) for k, (p, t, _) in env.items() if k[:3] != site]
    if not context:
        raise ValueError("empty environment")
    coords, types = map(np.asarray, zip(*context))
    out = np.zeros((len(points), 3, 7, len(EDGES) - 1))
    for j, group in enumerate([0, 0, 1, 2, 2, 2]):
        d = cdist(points[:, j], coords)
        i, k = np.where(d < EDGES[-1])
        np.add.at(out, (i, group, types[k], np.searchsorted(EDGES, d[i, k], "right") - 1), 1)
    return out


def train(excluded, seen):
    counts = np.zeros((3, 7, len(EDGES) - 1))
    audit = []
    for root in POOLS:
        for path in sorted(Path(root).rglob("????.pdb")):
            pdb = path.stem.upper()
            row = dict(path=str(path), pdb=pdb)
            audit.append(row)
            if pdb in excluded:
                row["skip"] = "excluded ID"
                continue
            data = path.read_bytes()
            row["sha"] = sha(data)
            if (
                data[:6] != b"HEADER"
                or data[62:66].decode() != pdb
                or b"EXPDTA    X-RAY DIFFRACTION" not in data
                or b"\nMODEL " in data
            ):
                row["skip"] = "header/method/model"
                continue
            seq = sequences(data)
            match = next(
                (name for name, old in seen.items() if any(related(s, old) for s in seq.values())),
                None,
            )
            if match:
                row["skip"] = f"related to {match}"
                continue
            env = atoms(data)
            reps = {}
            sites = []
            for chain, s in seq.items():
                if any(related(s, old) for old in reps.values()):
                    continue
                reps[chain] = s
                for k, (_, _, res) in env.items():
                    site = k[:3]
                    if k[0] != chain or res != b"ARG" or k[-1] != "CA":
                        continue
                    if all((*site, n) in env for n in NAMES + ["CB"]):
                        points = np.array([[env[*site, n][0] for n in NAMES]])
                        counts += features(points, env, site)[0]
                        sites.append(site)
            if not sites:
                row["skip"] = "no complete ARG"
                continue
            row["sites"] = sites
            excluded.add(pdb)
            seen.update({f"{pdb}:{c}": s for c, s in seq.items()})
    if not counts.sum():
        raise ValueError("empty training set")
    volumes = np.diff(np.array(EDGES) ** 3)
    expected = counts[..., -1:] * volumes / volumes[-1]
    return np.log((counts + 5) / (expected + 5)), audit


def save(name, value):
    with (OUT / name).open("x") as f:
        json.dump(value, f, indent=2, allow_nan=False)


def main():
    OUT.mkdir()
    jobs, seen, excluded = [], {}, set()
    for p, g in PANELS:
        panel = Path("tmp") / p
        for case in json.loads((panel / "plan.json").read_bytes()):
            if case["targets"][0]["res"] != "ARG":
                continue
            pdb = case["label"].split("-")[1]
            source = Path(case["input"]).read_bytes()
            seq = sequences(source)
            if not seq or sha(source) != case["source_sha"]:
                raise ValueError("invalid mask")
            excluded.add(pdb)
            seen.update({f"{pdb}:{c}": s for c, s in seq.items()})
            jobs.append((panel, Path("tmp") / g, case, source))
    if len(jobs) != 18 or len(excluded) != 18:
        raise ValueError("unexpected panel")
    weights, audit = train(excluded.copy(), seen)
    save(
        "rule.json",
        dict(
            rule=RULE,
            edges=EDGES,
            excluded=sorted(excluded),
            script_sha=sha(Path(__file__).read_bytes()),
            weights=weights.tolist(),
            training=audit,
        ),
    )
    rows, pending = [], []
    for panel, grid, case, source in jobs:
        row = dict(case=case["label"], source_sha=case["source_sha"], index=None, refusal="")
        rows.append(row)
        site = tuple(case["targets"][0]["site"])
        points, pools = freeze(panel, grid, case)
        ids = sorted(pools["clear"])
        if not ids:
            row["refusal"] = "no clear pose"
            continue
        scores = (features(points[ids], atoms(source), site) * weights).sum(axis=(1, 2, 3))
        row.update(index=ids[int(scores.argmax())], clear=ids, scores=scores.tolist())
        pending.append((case, row, points, site))
    save("blind.json", rows)
    for case, row, points, site in pending:
        parent = Path(case["parent"]).read_bytes()
        if sha(parent) != case["parent_sha"]:
            raise ValueError("parent changed")
        base = inventory(parent)
        ref = np.array([xyz(base[*site, n]) for n in NAMES])
        row["sym_rmsd"] = errors(points, ref)[row["index"]]
    with (OUT / "results.csv").open("x") as f:
        writer = csv.DictWriter(
            f,
            "case source_sha index sym_rmsd refusal".split(),
            extrasaction="ignore",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
