"""Bind upstream DatRecord ownership to the fixed PDB before private repair."""
import hashlib
from collections import defaultdict
from dataclasses import fields

from dvbfixer.chemical_reconstruction.research_decode import MAX_BYTES, parse_research_json
from dvbfixer.ffutils.dat import DatRecord


def read_upstream(path, atoms, missing):
    try:
        with path.open("rb") as stream:
            data = stream.read(MAX_BYTES + 1)
    except FileNotFoundError:
        if path.is_symlink():
            raise ValueError("dangling input .dat symlink") from None
        return None, None
    raw = parse_research_json(data)
    if not isinstance(raw, dict) or raw.keys() - {f.name for f in fields(DatRecord)} - {"total_added"}:
        raise ValueError("unsupported upstream .dat fields")
    if not isinstance(raw.get("added_atoms", []), list) or not isinstance(raw.get("residue_summary", {}), dict):
        raise ValueError("invalid upstream .dat atom inventory or summary")
    for field, kind in (("variant_overrides", dict), ("removed_residues", list),
                        ("templates", list), ("target_chains", dict)):
        if raw.get(field) is not None and not isinstance(raw[field], kind):
            raise ValueError(f"invalid upstream .dat {field}")
    record = DatRecord.from_dict(raw)
    count = raw.get("total_added", len(record.added_atoms))
    if type(count) is not int or count != len(record.added_atoms):
        raise ValueError("upstream .dat atom count mismatch")
    source = defaultdict(list)
    for atom in atoms:
        key = atom.chain_id, atom.sequence_number, atom.insertion_code, atom.name
        source[key].append((atom.residue_name, atom.element))
    seen = set()
    for entry in record.added_atoms:
        if not isinstance(entry, dict) or not all(isinstance(entry.get(k), str) for k in
                                                 ("chain", "resid", "icode", "atom", "resname", "element")):
            raise ValueError("invalid upstream .dat atom entry")
        key = entry["chain"], entry["resid"], entry["icode"].strip(), entry["atom"]
        if key in seen or source.get(key) != [(entry["resname"], entry["element"])]:
            raise ValueError(f"duplicate, absent or mismatched upstream .dat atom: {key}")
        seen.add(key)
    states = {(r.chain_id, r.sequence_number, r.insertion_code): ("HIP" if name == "HIS" else name)
              for r, name in missing}
    overrides = set()
    for label, variant in (record.variant_overrides or {}).items():
        parts = label.split(":")
        if len(parts) == 2:
            parts.append("")  # Pre-insertion-code DatRecord spelling.
        if len(parts) != 3 or not isinstance(variant, str) or not variant:
            raise ValueError("invalid upstream .dat variant declaration")
        key = parts[0], parts[1], parts[2].strip()
        if key in overrides or (key in states and states[key] != variant):
            raise ValueError(f"ambiguous or conflicting upstream variant: {label}={variant}")
        overrides.add(key)
    return record, hashlib.sha256(data).hexdigest()
