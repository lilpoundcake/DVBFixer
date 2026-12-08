"""Read-only inventory for the private reconstruction driver."""

import hashlib

from scripts.chemical_reconstruction_backbone_file import free_ends, terminal_oxygen
from scripts.chemical_reconstruction_file_controls import inventory

from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
from dvbfixer.chemical_reconstruction.source_preparation import prepare_source
from dvbfixer.model.diffusion.protein_atoms import CANONICAL_HEAVY_ATOMS
from dvbfixer.pdb_component_reconstruction import _component_ref
from dvbfixer.pdbutils.sequence_evidence import observed_peptide_continuity
from dvbfixer.renumber import _align_residues_to_reference, parse_seqres


def inspect(source):
    lines, atoms = _parse_source(source)
    report = dict(
        source_sha256=hashlib.sha256(source).hexdigest(),
        missing_atoms=[],
        missing_residues=[],
        missing_terminals=[],
        fragment_ends=[],
        alignment_warnings=[],
    )
    for (r, name), mask in inventory(source).items():
        report["missing_atoms"].append(
            dict(site=(r.chain_id, r.sequence_number, r.insertion_code), residue=name, atoms=mask)
        )
    for chain, seq in parse_seqres(lines).items():
        ordered = list(
            dict.fromkeys(
                (int(a.sequence_number), a.insertion_code, a.residue_name)
                for a in atoms
                if a.chain_id == chain and a.residue_name in CANONICAL_HEAVY_ATOMS
            )
        )
        if not ordered:
            report["alignment_warnings"].append(
                dict(chain=chain, reason="no observed canonical anchors")
            )
            continue
        continuity = observed_peptide_continuity(lines, chain, [k[:2] for k in ordered])
        _, alignment = _align_residues_to_reference(ordered, seq, continuity)
        if not alignment or alignment.ambiguous or alignment.substitutions:
            report["alignment_warnings"].append(
                dict(chain=chain, reason="unresolved SEQRES placement")
            )
            continue
        gaps = [
            ("N-terminal", 0, alignment.start),
            *(("internal", a, b) for a, b in alignment.internal_gaps),
            ("C-terminal", alignment.end, len(seq)),
        ]
        for kind, a, b in gaps:
            if a < b:
                report["missing_residues"].append(
                    dict(chain=chain, kind=kind, seqres_from=a + 1, seqres_to=b, residues=seq[a:b])
                )
    for r, name in free_ends(lines, atoms, fragments=report["fragment_ends"]):
        row = dict(site=(r.chain_id, r.sequence_number, r.insertion_code), residue=name, atom="OXT")
        try:
            terminal_oxygen([a for a in atoms if _component_ref(a) == r], atoms, row)
        except ValueError as exc:
            row["anchor_finding"] = str(exc)
        report["missing_terminals"].append(row)
    report["invalid_conect"] = [
        dict(line=m.line_number, reason=m.reason) for m in prepare_source(source).removed_metadata
    ]
    return report
