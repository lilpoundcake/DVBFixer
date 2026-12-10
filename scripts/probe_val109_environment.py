"""Private post-hoc 1LZT environment decomposition and frozen family-veto replay."""
import argparse
import csv
import itertools
import json
from collections import defaultdict
from pathlib import Path

import gemmi
import numpy as np
from scripts.chemical_reconstruction_trp_packing import contact_terms
from scripts.probe_branch_contact_selection import ARCHIVE, contact_scores
from scripts.probe_branch_donor_agreement import ROOT, points, save, sha

from dvbfixer.diagnose.geometry import VDW_RADII_ANGSTROM, signed_dihedral_degrees
from dvbfixer.domain.structure_identity import ComponentInstanceRef

SITE = ComponentInstanceRef(1, "A", "109", "", "", 1)
CASE = "1LZT-A109-VAL-CG1-CG2"
NAMES = ("CG1", "CG2")


def crystal(pdb, poses):
    st = gemmi.read_structure(str(pdb))
    if st.spacegroup_hm.strip() != "P 1":
        raise ValueError("this unit-cell translation audit is specific to P1")
    atoms = []
    for chain in st[0]:
        for res in chain:
            for atom in res:
                # Exclude the missing branches even in translated copies.
                own = chain.name == "A" and str(res.seqid) == "109"
                if own and atom.name in NAMES:
                    continue
                atoms.append((np.array(atom.pos.tolist()), atom.element.name.upper(),
                              f"{chain.name}/{res.name}{res.seqid}/{atom.name}",
                              own, res.het_flag == "A"))
    xyz = np.array([a[0] for a in atoms])
    results = {}
    for label, tips in poses.items():
        by_group = defaultdict(list)
        neighbors = defaultdict(list)
        protein_terms = defaultdict(float)
        # Bound images for the actual ASU coordinate extent, not just ±1 cells.
        frac = np.array([st.cell.fractionalize(gemmi.Position(*p)).tolist() for p in xyz])
        tf = np.array([st.cell.fractionalize(gemmi.Position(*p)).tolist() for p in tips.values()])
        reciprocal = st.cell.reciprocal()
        margin = 10*np.array([reciprocal.a, reciprocal.b, reciprocal.c])
        lo = np.ceil(tf.min(0)-frac.max(0)-margin).astype(int)
        hi = np.floor(tf.max(0)-frac.min(0)+margin).astype(int)
        for shift in itertools.product(*(range(a,b+1) for a,b in zip(lo,hi,strict=True))):
            image = any(shift)
            offset = np.array(st.cell.orthogonalize(gemmi.Fractional(*shift)).tolist())
            for name, pos in tips.items():
                dist = np.linalg.norm(xyz+offset-pos, axis=1)
                for i in np.flatnonzero(dist <= 10):
                    _, el, ident, own, protein = atoms[i]
                    if own and not image:
                        continue
                    group = "image" if image else "protein" if protein else "heterogen"
                    well, _ = contact_terms(np.array([(VDW_RADII_ANGSTROM["C"]+VDW_RADII_ANGSTROM[el])/dist[i]]))
                    by_group[group].append(well)
                    neighbors[group].append((float(dist[i]),name,ident,shift))
                    if group == "protein":
                        protein_terms[ident.rsplit("/",1)[0]] += well
        results[label] = dict(well={k:sum(v) for k,v in by_group.items()},
                              nearest={k:sorted(v)[:4] for k,v in neighbors.items()},
                              protein_terms=protein_terms)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=False)
    cases = json.loads((args.archive/"enrollment.json").read_bytes())
    decisions = json.loads((args.archive/"decisions.json").read_bytes())
    rows = []
    for c in cases:
        r = decisions[c["label"]]
        if r["status"] != "evaluated":
            continue
        folder = args.archive/c["label"]
        source = (folder/"input.pdb").read_bytes()
        assert sha(source) == c["source"]
        target = ComponentInstanceRef(**c["target"])
        original = (ROOT/c["original"]).read_bytes()
        assert sha(original) == c["original_sha"]
        waters = [line for line in original.splitlines() if line.startswith(b"HETATM") and
                  line[17:20] == b"HOH" and line[16:17] == b" " and line[76:78].strip() == b"O"
                  and float(line[54:60]) == 1]
        water_xyz = np.array([[float(line[i:i+8]) for i in (30,38,46)] for line in waters])
        scores = []
        for i in (r["baseline_index"], r["prior_index"]):
            pose = (folder/f"family{i}.pdb").read_bytes()
            well = contact_scores(source, pose, target, set(c["names"]))["well"]
            wt = 0.
            if waters:
                for n,p in points(pose, target, c["names"]).items():
                    distances = np.linalg.norm(water_xyz - p, axis=1)
                    wt += contact_terms((VDW_RADII_ANGSTROM[n[0]] + VDW_RADII_ANGSTROM["O"])/distances)[0]
            scores.append((well,wt))
        delta, water_delta = np.subtract(scores[1], scores[0])
        rows.append(dict(case=r["case"], panel=r["panel"], switch=r["prior_index"] != r["baseline_index"],
                         delta=delta, arm="prior" if delta < -1e-10 else "baseline",
                         water_count=len(waters), water_delta=water_delta,
                         wet_arm="prior" if delta + water_delta < -1e-10 else "baseline"))
    save(args.out/"decisions.json", rows)
    src = ARCHIVE/"trp-new-sources-01/1LZT.pdb"
    poses = {name:points((args.archive/CASE/(name+".pdb")).read_bytes(), SITE, NAMES)
             for name in ("family0","family1","family2","mean")}
    poses["deposited"] = points(src.read_bytes(), SITE, NAMES)
    env = crystal(src, poses)
    save(args.out/"environment.json", env)
    observed_chi = {}
    for path in (src, ROOT/"tests/fixtures/protein_context/scoring_followup/1AKI.pdb",
                 ARCHIVE/"trp-independent-sources/1LZA.pdb"):
        names = ("N","CA","CB","CG1")
        xyz = points(path.read_bytes(), SITE, names)
        observed_chi[path.stem] = signed_dihedral_degrees(*(xyz[n] for n in names))
    save(args.out/"deposition-chi.json", observed_chi)
    with (args.archive/"scores.csv").open() as stream:
        scores = {r["case"]:r for r in csv.DictReader(stream)}
    for row in rows:
        old = scores[row["case"]]
        row.update(baseline=old["baseline"], prior=old["prior"], veto=old[row["arm"]], wet=old[row["wet_arm"]])
    with (args.out/"results.csv").open("x") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
