"""Local geometry of saved repairs, using one validator and no pose score."""
import argparse
import json
import math
from functools import lru_cache
from itertools import combinations
from pathlib import Path

from openmm import unit
from openmm.app import PDBFile

from dvbfixer.chemical_reconstruction.measurement import angle_degrees, satisfied, torsion_degrees
from dvbfixer.diagnose.chemistry import _PEPTIDE_ANGLE_RANGES
from dvbfixer.diagnose.geometry import VDW_RADII_ANGSTROM
from dvbfixer.domain.structure_identity import ComponentInstanceRef
from scripts.chemical_reconstruction_all20_controls import HEAVY_POLICY, authority_for
from scripts.chemical_reconstruction_carboxylate_state import SOURCES, carboxylate_parent
from scripts.chemical_reconstruction_pdbfixer_recheck import key


@lru_cache
def topology(path):
    pdb = PDBFile(path)
    atoms = list(pdb.topology.atoms())
    xyz = pdb.positions.value_in_unit(unit.angstrom)
    coords = {key(a): tuple(xyz[a.index]) for a in atoms}
    elements = {key(a): a.element.symbol.upper() for a in atoms}
    adj = {k: set() for k in coords}
    for a, b in pdb.topology.bonds():
        adj[key(a)].add(key(b))
        adj[key(b)].add(key(a))
    return coords, elements, adj


@lru_cache
def authority(name, state, chain, number, ic):
    # Explicit GLH retains the acid proton and distinct oxygen identities.
    # Only the deprotonated GLU state uses the acetate projection.
    if (name, state) == ("GLU", "GLH"):
        return authority_for(name, state, ComponentInstanceRef(1, chain, number, ic), {})
    return authority_for(name, state, ComponentInstanceRef(1, chain, number, ic), {},
                         parent=carboxylate_parent(name) if name in SOURCES else None)


def audit(path, name, state, site, generated, *, fixed_context=None, contact_details=None,
          coordination=()):
    if not generated or any(len(p) != 3 or not all(math.isfinite(x) for x in p) for p in generated.values()):
        return ["empty-or-nonfinite-proposal"]
    fixed, elements, adj = topology(path)
    new = {(*site, n): p for n, p in generated.items()}
    if fixed_context is not None:
        if fixed_context.keys() != fixed.keys()-new.keys():
            raise ValueError("fixed context must contain exactly the non-generated atoms")
        fixed = fixed_context
    xyz = fixed | new
    auth = authority(name, state, *site)
    graph = auth.state.graph
    ideal = {a.name: a.ideal_position for a in graph.atoms if a.element not in {"H", "D"}}
    neighbours = {n: set() for n in ideal}
    issues = set()
    for bond in graph.bonds:
        a, b = bond.atom1, bond.atom2
        if a not in ideal or b not in ideal:
            continue
        neighbours[a].add(b)
        neighbours[b].add(a)
        if {a, b} & generated.keys():
            if abs(math.dist(xyz[*site, a], xyz[*site, b])-bond.ideal_length) > HEAVY_POLICY.bond_tolerance_angstrom:
                issues.add("bond")
    for center, others in neighbours.items():
        for a, b in combinations(others, 2):
            names = (a, center, b)
            if set(names) & generated.keys():
                actual = angle_degrees(*(xyz[*site, n] for n in names))
                if abs(actual-angle_degrees(*(ideal[n] for n in names))) > HEAVY_POLICY.angle_tolerance_degrees:
                    issues.add("angle")
    for constraint in auth.constraints(minimum_volume=.05, planar_tolerance_angstrom=.05):
        names = [a.name for a in constraint.atoms]
        if set(names) & generated.keys() and not satisfied(constraint, tuple(xyz[*site, n] for n in names)):
            issues.add(constraint.kind.value)
    for atom in new:
        excluded = {atom}
        for _ in range(3):
            excluded |= {b for a in excluded for b in adj[a]}
        for other in xyz.keys()-excluded:
            if coordination and frozenset((atom, other)) in coordination:
                continue
            threshold = VDW_RADII_ANGSTROM[elements[atom]]+VDW_RADII_ANGSTROM[elements[other]]-.9
            if math.dist(xyz[atom], xyz[other]) <= threshold:
                issues.add("severe-clash")
                if contact_details is not None:
                    row = dict(target=atom, partner=other, distance_A=math.dist(xyz[atom],xyz[other]),
                               cutoff_A=threshold, directional_hbond_candidate=False)
                    if elements[other] == "H" and elements[atom] == "O" and len(adj[other]) == 1:
                        donor, = adj[other]
                        if elements[donor] in {"N","O"}:
                            angle = angle_degrees(xyz[donor],xyz[other],xyz[atom])
                            distance = math.dist(xyz[donor],xyz[atom])
                            row.update(donor=donor, dha_degrees=angle, da_distance_A=distance,
                                       directional_hbond_candidate=(1.4<=row["distance_A"]<=2.6
                                                                    and 2.5<=distance<=3.4 and angle>=120))
                    contact_details.append(row)
    for n in ("N", "C", "SG"):
        k = (*site, n)
        for other in adj.get(k, ()):
            if other[:3] == site:
                continue
            if n == other[-1] == "SG" and k in new and not 1.85 <= math.dist(xyz[k], xyz[other]) <= 2.25:
                issues.add("disulfide")
            if {n, other[-1]} != {"C", "N"}:
                continue
            c, nitrogen = (k, other) if n == "C" else (other, k)
            atoms = {"C": c, "+N": nitrogen, "CA": (*c[:3], "CA"), "O": (*c[:3], "O"),
                     "+CA": (*nitrogen[:3], "CA")}
            if {c, nitrogen} & new.keys() and abs(math.dist(xyz[c], xyz[nitrogen])-1.33) > .10:
                issues.add("peptide-bond")
            for names, (lo, hi) in _PEPTIDE_ANGLE_RANGES.items():
                keys = [atoms[label] for label in names]
                if set(keys) & new.keys() and not lo <= angle_degrees(*(xyz[a] for a in keys)) <= hi:
                    issues.add("peptide-angle")
            omega = [atoms[label] for label in ("CA", "C", "+N", "+CA")]
            if set(omega) & new.keys() and 30 < abs(torsion_degrees(tuple(xyz[a] for a in omega))) < 150:
                issues.add("peptide-planarity")
    return sorted(issues)


def run(root, output):
    rows = []
    for panel in ("01", "1TIM"):
        model = json.loads((root/f"sidechain-only-recheck-{panel}/results.json").read_text())
        fixer = json.loads((root/f"pdbfixer-recheck-{panel}/scores.json").read_text())
        for m, f in zip(model, fixer, strict=True):
            assert (m["residue"], m["label"]) == (f["residue"], f["label"])
            site = ("A", m["number"], "")
            coords, _, _ = topology(m["path"])
            row = dict(panel=panel, residue=m["residue"], label=m["label"])
            for method, points in (("prototype", m.get("positions")), ("pdbfixer", f.get("positions")),
                                   ("source", {n: coords[*site, n] for n in m["mask"]})):
                if points is not None and set(points) != set(m["mask"]):
                    raise ValueError("incomplete saved candidate")
                row[method] = None if points is None else audit(m["path"], m["residue"], m["state"], site, points)
            rows.append(row)
    with output.open("x") as stream:
        json.dump(rows, stream, indent=2)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    run(**vars(parser.parse_args()))
