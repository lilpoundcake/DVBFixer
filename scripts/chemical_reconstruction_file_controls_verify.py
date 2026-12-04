"""Constructor-free file-panel readback and postselection legacy comparison."""
import argparse
import hashlib
import json
import math
from pathlib import Path

from scripts.chemical_reconstruction_file_controls import (
    MASK, PANELS, atom_key, inventory, verify_pair,
)
from scripts.chemical_reconstruction_aromatic_inputs import pinned
from scripts.chemical_reconstruction_distal_planes import load
from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source, select_interior_target
from dvbfixer.chemical_reconstruction.research_decode import decode_research_record
from dvbfixer.chemical_reconstruction.staged_contracts import StagedResult
from dvbfixer.domain.structure_identity import ExactAtomRef
from dvbfixer.ffutils.dat import DatRecord


def verify(root):
    results = {}
    for name, (pin, numbers) in PANELS.items():
        directory = root/name
        original = pinned(Path("tests/fixtures/protein_context/ncac_followup")/(name+".pdb"), pin)
        lines, atoms = _parse_source(original)
        references = {atom_key(a): a.position for a in atoms if a.chain_id == "A" and
                      a.sequence_number in numbers and a.residue_name == "LYS" and a.name in MASK}
        omit = {a.line_index for a in atoms if atom_key(a) in references}
        source = (directory/"input.pdb").read_bytes()
        if len(references) != 8 or source != "".join(
                line for i, line in enumerate(lines) if i not in omit and not line.startswith("MASTER")).encode():
            raise ValueError("panel source or mask mismatch")
        decision = json.loads((directory/"decision.json").read_bytes())
        bundle = directory/"accepted"
        files = [directory/"legacy.pdb"]
        missing = inventory(source)
        targets = {select_interior_target(source, "LYS", chain="A", number=n) for n in numbers}
        covered = missing == {(t, "LYS"): MASK for t in targets}
        if not covered:
            if decision.get("refused") != "file damage exceeds declared targets" or bundle.exists():
                raise ValueError("uncovered file was not refused")
        else:
            # This panel's two admitted sites are pinned, independently of decision.json.
            if name != "1PGB":
                raise ValueError("unexpected admitted panel")
            panel = directory/"sites"
            manifest = "9c1ef5bf45344ae8af49de1068657d4afc98bf787de4d963f14b9a0baaee036b"
            if load(panel, manifest, "enrollment.json")["source"] != hashlib.sha256(source).hexdigest():
                raise ValueError("staged parents belong to another source")
            expected = {}
            for n in numbers:
                row = load(panel, manifest, "A-LYS"+n+"-H.json")
                result = decode_research_record(json.dumps(row).encode(), StagedResult)
                if not result.audit or not result.audit.passed or result.rounded is None:
                    raise ValueError("nonpassing site in accepted pair")
                for o in result.rounded.generated_heavy+result.rounded.generated_hydrogens:
                    if o.identity in expected or o.identity.component.sequence_number != n:
                        raise ValueError("duplicate or misassigned site output")
                    expected[o.identity] = o
            verify_pair(bundle, source, expected)
            files.append(bundle/"output.pdb")
        scores = results[name] = {}
        for pdb in files:
            output = {atom_key(a): a for a in _parse_source(pdb.read_bytes())[1]}
            rows = DatRecord.load(pdb.with_suffix(".dat")).added_atoms
            added = {(r["chain"], r["resid"], r["icode"].strip(), r["atom"]) for r in rows}
            for (r, _), names in missing.items():
                for n in names:
                    if ExactAtomRef(r, n) not in output or (r.chain_id, r.sequence_number, r.insertion_code, n) not in added:
                        raise ValueError("unaccounted heavy addition")
            scores[pdb.name] = {n: math.sqrt(sum(math.dist(point, output[a].position)**2
                                for a, point in references.items() if a.component.sequence_number == n)/len(MASK))
                                for n in numbers}
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    print(json.dumps(verify(parser.parse_args().root), indent=2))
