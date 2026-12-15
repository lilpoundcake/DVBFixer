"""Private matched-candidate ARG ranking; held-out coordinates enter only scoring."""

import csv
import json
from pathlib import Path

import numpy as np
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.PDB import PDBParser, PPBuilder
from Bio.PDB.Polypeptide import protein_letters_3to1

from dvbfixer.diagnose.geometry import signed_dihedral_degrees
from scripts.probe_h_ranked_rotamers import baseline_readback
from scripts.probe_public_branch_panel import chains, key, records, sha, xyz

ROOT = Path("tmp")
DONORS = ROOT / "arg-prior-donors-01"
TEST = ("1STN", "3SSI", "1PHT", "1SRL", "2LYZ")
IDS = """1TIM 1AKE 1CA2 1GCI 2GBP 1RHD 1A3N 1IGD 1CRN 1ROP 1BTA 1ENH 2RN2
1UBQ 1IG5 1FKB 1PHH 1CTS 8ACN 1MDH 1ALD 3PGK 1PII 1FBA 1I1W 1DTS 1GD1 1XNB
1A4I 1CSE 1LMB 1GKY 1HKA 1MNS 1ALC 1AKI 1STN""".split()
SPINE = "N CA CB CG CD NE CZ".split()


def families(code):
    path = DONORS / f"{code}.json"
    if not path.exists():
        return set()
    return set(json.loads(path.read_bytes())[code.lower()]["CATH"])


def angles(prev, res, following):
    spine = [res[n] for n in SPINE]
    groups = [
        [prev["C"], res["N"], res["CA"], res["C"]],
        [res["N"], res["CA"], res["C"], following["N"]],
    ]
    groups.extend(spine[i : i + 4] for i in range(4))
    return [signed_dihedral_degrees(*(a.coord for a in group)) for group in groups]


def related(aligner, seq, other):
    hits = aligner.align(seq, other)
    if hits.score <= 0:
        return False
    hit = hits[0]
    length = sum(b - a for a, b in hit.aligned[0])
    return length >= 0.7 * min(len(seq), len(other)) and hit.counts().identities >= 0.3 * length


def library(cases):
    excluded = set.union(*(families(code) for code in TEST))
    sequences = [seq for c in cases for seq in chains(Path(c["input"]).read_bytes())]
    aligner = PairwiseAligner(
        mode="local",
        substitution_matrix=substitution_matrices.load("BLOSUM62"),
        open_gap_score=-10,
        extend_gap_score=-1,
    )
    samples, manifest = [], []
    for code in IDS:
        path = DONORS / f"{code}.pdb"
        model = PDBParser(QUIET=True).get_structure(code, path)
        hdr = model.header
        fam = families(code)
        if (
            code in TEST
            or not fam
            or fam & excluded
            or hdr["structure_method"] != "x-ray diffraction"
            or not hdr["resolution"]
            or hdr["resolution"] > 2.5
        ):
            continue
        for chain in model[0]:
            seq = "".join(
                protein_letters_3to1[r.resname] for r in chain if r.resname in protein_letters_3to1
            )
            if not seq or any(related(aligner, seq, other) for other in sequences):
                continue
            sequences.append(seq)
            for peptide in PPBuilder().build_peptides(chain):
                for prev, res, following in zip(peptide, peptide[1:], peptide[2:]):
                    if res.resname != "ARG":
                        continue
                    if not set((*SPINE, "O", "C", "NH1", "NH2")) <= set(res.child_dict):
                        continue
                    if any(
                        a.is_disordered() or a.occupancy != 1
                        for a in [*res, prev["C"], following["N"]]
                    ):
                        continue
                    values = angles(prev, res, following)
                    if None not in values:
                        samples.append(values)
                        manifest.append((code, chain.id, *res.id, sha(path.read_bytes())))
    return np.array(samples), manifest


def descriptors(path, site):
    chain, number, insertion = site
    chain = PDBParser(QUIET=True).get_structure("pose", path)[0][chain]
    for peptide in PPBuilder().build_peptides(chain, aa_only=False):
        for prev, res, following in zip(peptide, peptide[1:], peptide[2:]):
            if res.id[1:] == (int(number), insertion or " "):
                return angles(prev, res, following)
    raise ValueError(f"unconnected target in {path}")


def position(path, site, names):
    return {
        key(line)[3]: np.array(xyz(line))
        for line in records(path.read_bytes())
        if key(line)[:3] == tuple(site) and key(line)[3] in names
    }


def rms(path, truth, target):
    points = position(path, target["site"], target["names"])
    swap = {"NH1": "NH2", "NH2": "NH1"}
    return min(
        np.sqrt(
            np.mean([sum((points[k] - truth[mapping.get(k, k)]) ** 2) for k in target["names"]])
        )
        for mapping in ({}, swap)
    )


def table(path, rows):
    with path.open("x") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main(out):
    out.mkdir()
    panels = [
        ("arg35-rule-panel", "pregrid-allposes-01", "arg35-rule-original"),
        ("arg-rule-arg29-01", "arg-rule-arg29-01/shortlist", "arg-rule-arg29-01-original"),
        ("arg-prior-fine-01", "arg-prior-fine-01/shortlist", "arg-prior-fine-obc-01"),
    ]
    jobs = [
        (c, ROOT / poses / c["label"], ROOT / obc / c["label"] / "solvated/ranking.json")
        for panel, poses, obc in panels
        for c in json.loads((ROOT / panel / "plan.json").read_bytes())
    ]
    samples, manifest = library([c for c, _, _ in jobs])
    (out / "donors.json").write_text(json.dumps(manifest))
    scores = []
    for c, folder, energy in jobs:
        for row in json.loads(energy.read_bytes())["rows"]:
            if row["failed"]:
                continue
            pose = folder / row["candidate"] / "prepared.pdb"
            diff = (samples - descriptors(pose, c["targets"][0]["site"]) + 180) % 360 - 180
            density = np.exp(-0.5 * ((diff / [30, 30, 20, 20, 20, 20]) ** 2).sum(axis=1)).sum()
            scores.append(
                dict(case=c["label"], pose=str(pose), density=density, energy=row["energy_kj_mol"])
            )
    table(out / "blind.csv", scores)
    coverage = []
    for c, folder, _ in jobs:
        (t,) = c["targets"]
        parent = Path(c["parent"])
        assert sha(parent.read_bytes()) == c["parent_sha"]
        truth = position(parent, t["site"], t["names"])
        rows = [r for r in scores if r["case"] == c["label"]]
        for rule, reverse in (("density", True), ("energy", False)):
            for index, row in enumerate(sorted(rows, key=lambda r: r[rule], reverse=reverse), 1):
                row[rule + "_rank"] = index
        for row in rows:
            row["rmsd"] = rms(Path(row["pose"]), truth, t)
        if folder.parent.parent.name != "arg-prior-fine-01":
            continue
        pool = folder.parent.parent / "pool" / c["label"]
        paths = list(pool.glob("pose-*-run-1/prepared.pdb"))
        distances = [(rms(path, truth, t), path) for path in paths]
        near = [path for d, path in distances if d <= 1]
        source = Path(c["input"]).read_bytes()
        coverage.append(
            dict(
                case=c["label"],
                grid=len(json.loads((pool / "selection.json").read_bytes())["trials"]),
                eligible=len(paths),
                best=min(distances)[0],
                near=len(near),
                audited_near=sum(all(baseline_readback(p, source, t).values()) for p in near),
                shortlisted_near=sum(r["rmsd"] <= 1 for r in rows),
            )
        )
    table(out / "coverage.csv", coverage)
    table(out / "scored.csv", scores)


if __name__ == "__main__":
    import sys

    main(Path(sys.argv[1]))
