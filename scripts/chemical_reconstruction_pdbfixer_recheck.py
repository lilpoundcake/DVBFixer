"""Paired heavy-coordinate benchmark against frozen prototype outcomes."""
import argparse
import hashlib
import json
import math
from pathlib import Path

from openmm import Platform, unit
from pdbfixer import PDBFixer

from dvbfixer.ffutils.geometry import rebuild_missing_atoms_with_retry


def key(atom):
    residue = atom.residue
    return residue.chain.id, residue.id, residue.insertionCode.strip(), atom.name


def score_panel(panel, output):
    output.mkdir(exist_ok=False)
    results = []
    for row in json.loads((panel/"results.json").read_text()):
        record = dict(residue=row["residue"], label=row["label"], prototype=row.get("rmsd"))
        path = panel/f"{row['residue']}-{row['label']}"/"input.pdb"
        original = Path(row["path"]).read_bytes()
        if hashlib.sha256(original).hexdigest() != row["sha256"]:
            raise RuntimeError("reference no longer matches frozen source")
        lines = original.splitlines(keepends=True)
        held = [l for l in lines if l.startswith(b"ATOM  ") and l[21:22] == b"A"
                and l[22:26].strip().decode() == row["number"] and not l[26:27].strip()
                and l[17:20].decode() == row["residue"] and l[12:16].strip().decode() in row["mask"]]
        if len(held) != len(row["mask"]) or path.read_bytes() != b"".join(l for l in lines if l not in held):
            raise RuntimeError("damaged file differs from enrolled mask")
        targets = {("A", row["number"], "", n) for n in row["mask"]}
        fixer = PDBFixer(filename=str(path))
        fixer.platform = Platform.getPlatformByName("CPU")
        fixer.findMissingResidues()
        fixer.missingResidues = {}
        fixer.findMissingAtoms()
        # Compare the same task, without adding terminal OXT or repairing
        # pre-existing damage elsewhere in the reference protein.
        fixer.missingTerminals = {}
        fixer.missingAtoms = {r: [a for a in atoms if (r.chain.id, r.id, r.insertionCode.strip(), a.name) in targets]
                              for r, atoms in fixer.missingAtoms.items()}
        fixer.missingAtoms = {r: atoms for r, atoms in fixer.missingAtoms.items() if atoms}
        try:
            rebuild_missing_atoms_with_retry(fixer)
            points = fixer.positions.value_in_unit(unit.angstrom)
            predicted = {key(a): tuple(round(x, 3) for x in points[a.index]) for a in fixer.topology.atoms()
                         if key(a) in targets}
            if predicted.keys() != targets:
                raise ValueError("PDBFixer left requested atoms missing")
            errors = []
            for line in held:
                reference = tuple(float(line[i:i+8]) for i in (30, 38, 46))
                errors.append(math.dist(predicted["A", row["number"], "", line[12:16].strip().decode()], reference))
            if not all(math.isfinite(e) for e in errors):
                raise ValueError("nonfinite reconstruction")
            record.update(pdbfixer=math.sqrt(sum(e*e for e in errors)/len(errors)),
                          positions={k[-1]: v for k, v in predicted.items()})
        except ValueError as exc:
            record.update(pdbfixer=None, reason=str(exc))
        results.append(record)
        (output/"scores.json").write_text(json.dumps(results, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=Path)
    parser.add_argument("output", type=Path)
    score_panel(**vars(parser.parse_args()))
