"""Replay only generated-H rotations on a saved, matched shared-prepare panel."""
import csv
import json
import shutil
import sys
from pathlib import Path

from openmm import unit
from openmm.app import PDBFile

from dvbfixer.prepare.hydrogen_contacts import clear_shared_protein_contacts
from scripts.probe_matched_coverage import evaluate
from scripts.probe_public_branch_panel import key, records
from scripts.readback_matched_coverage import readback


def main(panel, out):
    out.mkdir()
    rows = []
    for case in json.loads((panel / "plan.json").read_bytes()):
        src = Path(case["input"])
        old = src.parent / "shared-heavy"
        dest = out / case["label"]
        folder = dest / "frozen-h"
        folder.mkdir(parents=True)
        shutil.copyfile(src, dest / "input.pdb")
        case["input"] = str(dest / "input.pdb")
        moved = 0
        if (old / "prepared.pdb").exists():
            path = old / "prepared.pdb"
            model = PDBFile(str(path))
            fixed = {key(l) for l in records(src.read_bytes())}
            before = model.positions.value_in_unit(unit.angstrom)
            clear_shared_protein_contacts(model, fixed, set())
            after = model.positions.value_in_unit(unit.angstrom)
            lines = path.read_bytes().splitlines(True)
            indices = [i for i, l in enumerate(lines) if l.startswith((b"ATOM  ", b"HETATM"))]
            for atom, i in zip(model.topology.atoms(), indices, strict=True):
                line = lines[i]
                if int(atom.id) != int(line[6:11]):
                    raise ValueError("ambiguous PDB atom transport")
                if before[atom.index] != after[atom.index]:
                    if atom.element.symbol != "H" or key(line) in fixed:
                        raise ValueError("changed heavy atom or observation")
                    position = "".join(f"{v:8.3f}" for v in after[atom.index]).encode("ascii")
                    lines[i] = line[:30] + position + line[54:]
                    moved += 1
            (folder / "prepared.pdb").write_bytes(b"".join(lines))
            shutil.copyfile(old / "prepared.dat", folder / "prepared.dat")
        else:
            shutil.copyfile(old / "run.log", folder / "run.log")
        row = {k: str(v) for k, v in evaluate(case, "frozen-h").items()}
        readback(case, row)
        rows.append(row | {"changed_H": moved})
    with (out / "verified.csv").open("x") as stream:
        writer = csv.DictWriter(stream, fieldnames=dict.fromkeys(k for row in rows for k in row))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
