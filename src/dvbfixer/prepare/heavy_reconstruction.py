"""Transfer a chemical heavy-atom proposal into the shared preparation topology."""
import json
import math
import tempfile
from pathlib import Path

from openmm import unit
from openmm.app import PDBFile, Topology

from dvbfixer.ffutils.dat import DatRecord
from dvbfixer.ffutils.geometry import assert_all_l
from dvbfixer.model.diffusion.protein_atoms import CANONICAL_HEAVY_ATOMS
from dvbfixer.prepare.reconstruction import run_checkout


def water_occupancies(source):
    result = {}
    with Path(source).open() as stream:
        for line in stream:
            if (line.startswith(("ATOM  ", "HETATM")) and line[17:20] == "HOH"
                    and line[12:16].strip() == "O" and float(line[54:60]) != 1):
                key = line[21:27]
                if key in result:
                    raise ValueError(f"{key}: ambiguous partially occupied water")
                result[key] = (line[30:54], line[54:66])
    return result


def restore_water_occupancies(path, observed, *, required):
    if not observed:
        return
    lines = path.read_text().splitlines(True)
    found = set()
    for i, line in enumerate(lines):
        if (line.startswith(("ATOM  ", "HETATM")) and line[17:20] == "HOH"
                and line[12:16].strip() == "O" and line[21:27] in observed):
            key = line[21:27]
            coords, metadata = observed[key]
            if key in found or coords != line[30:54]:
                raise ValueError(f"{key}: retained partial water identity or position changed")
            found.add(key)
            lines[i] = line[:54] + metadata + line[66:]
    if required and found != observed.keys():
        raise ValueError("shared prepare lost retained partially occupied waters")
    path.write_text("".join(lines))


def _key(atom):
    r = atom.residue
    return r.chain.id, r.id, r.insertionCode.strip(), atom.name


def naming_snapshot(path):
    """Bind the final naming rewrite by serial, site, element and position."""
    snapshot = {}
    with Path(path).open() as stream:
        for line in stream:
            if line.startswith(("ATOM  ", "HETATM")):
                marker = (line[6:11], line[21:27], line[30:54], line[76:78])
                if marker in snapshot:
                    raise ValueError("ambiguous atom during preparation naming conversion")
                snapshot[marker] = (line[21], line[22:26].strip(), line[26].strip(),
                                    line[12:16].strip(), line[17:20].strip())
    return snapshot


def rename_ownership(record, before, after):
    if before.keys() != after.keys():
        raise ValueError("naming conversion changed atom identity, position or element")
    names = {identity[:4]: after[marker] for marker, identity in before.items()}
    if len(names) != len(before) or len({v[:4] for v in after.values()}) != len(after):
        raise ValueError("naming conversion has colliding atom names")
    record.residue_summary = {}
    for row in record.added_atoms:
        k = row["chain"], row["resid"], row["icode"].strip(), row["atom"]
        if k not in names:
            raise ValueError(f"{k}: restraint identity absent before naming conversion")
        *_, row["atom"], row["resname"] = names[k]
        label = f"{row['chain']}/{row['resname']}{row['resid']}"
        counts = record.residue_summary.setdefault(label, {"heavy": 0, "hydrogen": 0})
        counts["hydrogen" if row["element"] in {"H", "D"} else "heavy"] += 1


def _edges(topology):
    return {frozenset((_key(a), _key(b))) for a, b in topology.bonds()}


def rebuild(fixer, source, output, variants, observed_waters, ion_ccds=(), ff_xmls=()):
    targets = {}
    for table in (fixer.missingAtoms, fixer.missingTerminals):
        for residue, entries in table.items():
            targets.setdefault(residue, set()).update(a if isinstance(a, str) else a.name for a in entries)
    if not any(targets.values()):
        assert_all_l(fixer.topology, fixer.positions)
        return
    rows = []
    expected = set()
    for r, names in targets.items():
        if not names:
            continue
        site = (r.chain.id, r.id, r.insertionCode.strip())
        state = variants.get(site, r.name)
        if r.name not in CANONICAL_HEAVY_ATOMS or not names <= set(CANONICAL_HEAVY_ATOMS[r.name]) | {"OXT"}:
            raise ValueError(f"{site}: no chemical heavy-atom authority for {r.name} {sorted(names)}")
        zinc_n = (r.name == "HIS" and names in ({"ND1"}, {"NE2"})
                  and any(n == "ZN" for n, _, _ in ion_ccds))
        if not zinc_n and ((r.name == "HIS" and state != "HIP") or state not in (r.name, "HIP")):
            raise ValueError(f"{site}: unqualified damaged residue state {state}")
        rows.append(dict(site=site, residue=r.name, state=state, atoms=sorted(names)))
        expected.update((*site, n) for n in names)
    work = Path(tempfile.mkdtemp(prefix=output.name + ".heavy-", dir=output.parent)).resolve()
    print(f"Chemical heavy-atom evidence: {work}", flush=True)
    snapshot = work / "snapshot.pdb"
    with snapshot.open("w") as stream:
        # OpenMM writes bonds but not original coordination declarations.
        with Path(source).open() as original:
            stream.writelines(l for l in original if l.startswith(("LINK  ", "SSBOND")))
        PDBFile.writeFile(fixer.topology, fixer.positions, stream, keepIds=True)
    restore_water_occupancies(snapshot, observed_waters, required=False)
    (work / "mask.json").write_text(json.dumps(rows, indent=2))
    if ion_ccds:
        (work / "ions.json").write_text(json.dumps(ion_ccds))
    result = run_checkout("chemical_reconstruction_shared_heavy", work)
    decision_path = work / "decision.json"
    if not decision_path.exists():
        raise ValueError(f"chemical builder did not finish; see {work}")
    decision = json.loads(decision_path.read_text())
    if result.returncode or decision["status"] != "accepted":
        raise ValueError(decision.get("reason", "chemical heavy repair refused"))
    record = DatRecord.load(work / "candidate.dat")
    if record.added_keys() != expected:
        raise ValueError("chemical heavy ownership differs from the requested mask")
    for label, state in (record.variant_overrides or {}).items():
        site = tuple(label.split(":"))
        if variants.get(site, state) != state:
            raise ValueError(f"{site}: variant conflicts with neutral coordination state {state}")
        variants[site] = state
    proof = work / "metal-proof.json"
    if proof.exists():
        data = json.loads(proof.read_bytes())
        data["ff_xmls"] = list(ff_xmls)
        (output.parent / proof.name).write_text(json.dumps(data))
    candidate = PDBFile(str(work / "candidate.pdb"))
    old = {_key(a): a for a in fixer.topology.atoms()}
    after = {_key(a): a for a in candidate.topology.atoms()}
    sites = [(r.chain.id, r.id, r.insertionCode.strip()) for r in fixer.topology.residues()]
    if (len(old) != fixer.topology.getNumAtoms() or len(after) != candidate.topology.getNumAtoms()
            or old.keys() & expected or after.keys() != old.keys() | expected):
        raise ValueError("chemical transfer changed atom identities")
    # GLYCAM can split a retained free sugar into 0GB/ROH at one site.
    # Their atom keys and stored topology stay distinct. Only a *target*
    # must identify one residue for the assignment of newly generated atoms.
    if any(sites.count(k) != 1 for k in {a[:3] for a in expected}):
        raise ValueError("chemical target site does not identify a unique residue")
    for k, a in old.items():
        b = after[k]
        if (a.residue.name != b.residue.name or a.element != b.element or
                math.dist(fixer.positions[a.index].value_in_unit(unit.angstrom),
                          candidate.positions[b.index].value_in_unit(unit.angstrom)) > 0.00087):
            raise ValueError(f"{k}: chemical snapshot changed a fixed observation")
    original_edges = _edges(fixer.topology)
    if {edge for edge in _edges(candidate.topology) if edge <= old.keys()} != original_edges:
        raise ValueError("chemical snapshot cannot represent the retained bond graph")
    new_by_site = {}
    for k in sorted(expected):
        new_by_site.setdefault(k[:3], []).append(after[k])
    # Keep original coordinates (including sub-PDB precision), residue order,
    # explicit bond orders, charges and cell. Import only requested additions.
    topology = Topology()
    topology.setPeriodicBoxVectors(fixer.topology.getPeriodicBoxVectors())
    atoms = {}
    positions = []
    for chain in fixer.topology.chains():
        ch = topology.addChain(chain.id)
        for r in chain.residues():
            res = topology.addResidue(r.name, ch, r.id, r.insertionCode)
            for a in r.atoms():
                atoms[_key(a)] = topology.addAtom(a.name, a.element, res, a.id, a.formalCharge)
                positions.append(fixer.positions[a.index].value_in_unit(unit.nanometer))
            for a in new_by_site.pop((chain.id, r.id, r.insertionCode.strip()), []):
                atoms[_key(a)] = topology.addAtom(a.name, a.element, res)
                positions.append(candidate.positions[a.index].value_in_unit(unit.nanometer))
    for bond in fixer.topology.bonds():
        topology.addBond(atoms[_key(bond.atom1)], atoms[_key(bond.atom2)], bond.type, bond.order)
    for bond in candidate.topology.bonds():
        a, b = _key(bond.atom1), _key(bond.atom2)
        if a in expected or b in expected:
            topology.addBond(atoms[a], atoms[b], bond.type, bond.order)
    positions = positions * unit.nanometer
    assert_all_l(topology, positions)
    fixer.topology, fixer.positions = topology, positions
