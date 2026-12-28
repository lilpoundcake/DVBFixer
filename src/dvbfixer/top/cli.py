"""CLI parsing + FF-directory constants for ``dvbfixer top``.

Split out of the flat ``top.py`` in Phase 2.4 of the revision plan.
Argparse only — safe to import without OpenMM / rtp_parser. Shared
constants (``FF_DIR``, ``FF_CHOICES``) live here so the pipeline and
its future extracted submodules (``rtp_build`` / ``ff_data`` /
``writers`` / ``acpype``) can pick them up without a circular dep.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from dvbfixer.cli_types import disulfide_spec, histidine_spec, protonation_spec
from dvbfixer.top.capabilities import (
    DEFAULT_TOPOLOGY_FORCE_FIELD,
    ION_SET_CHOICES,
    TOPOLOGY_FORCE_FIELDS,
    WATER_CHOICES,
)


# Bundled GROMACS force-field directories. ``FF_DIR`` points at the
# top-level ``FF/`` folder shipped with the package; ``FF_CHOICES``
# maps the ``--ff`` short name to its subdirectory.
def bundled_ff_root() -> Path:
    """Locate bundled GROMACS data in a checkout or an installed wheel."""
    source_root = Path(__file__).resolve().parents[3] / "FF"
    installed_root = Path(sys.prefix) / "share" / "dvbfixer" / "FF"
    if source_root.is_dir():
        return source_root
    return installed_root


FF_DIR = bundled_ff_root()
FF_CHOICES = {name: descriptor.bundle for name, descriptor in TOPOLOGY_FORCE_FIELDS.items()}


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        prog="dvbfixer top",
        description="Generate GROMACS topology files from a structure",
    )
    io = parser.add_argument_group("Input / output")
    io.add_argument("input", help="Input PDB, GRO, PDBx/mmCIF, or crystallographic CIF file")
    io.add_argument("-o", "--output", help="Output .top filename in an existing directory "
                    "(default: topol.top beside input). ACPYPE writes topol.top in that directory.")
    io.add_argument("--pdb", help="Output PDB file with topology-matched atom names")

    ff = parser.add_argument_group("Force field / solvation")
    ff.add_argument("--ff", choices=tuple(TOPOLOGY_FORCE_FIELDS),
                    default=DEFAULT_TOPOLOGY_FORCE_FIELD,
                    help="GROMACS force field (default: amber; amber19sb is protein-only)")
    ff.add_argument("--ff-dir", help="Custom force field directory")
    ff.add_argument("--water", default="tip3p",
                    choices=WATER_CHOICES,
                    help="Water model (default: tip3p; validated against the selected force field)")
    ff.add_argument("--ion-set", default="auto", dest="ion_set",
                    choices=ION_SET_CHOICES,
                    help="Ion parameter set (default: auto, picks the exact set matched "
                         "to the selected force field and water model)")

    protonation = parser.add_argument_group("Protonation / bonds")
    protonation.add_argument("--ss", action="append", default=[], type=disulfide_spec,
                             help="Disulfide bond: CHAIN1:NUM1:CHAIN2:NUM2 (repeatable)")
    protonation.add_argument("--his", action="append", default=[], type=histidine_spec,
                             help="HIS protonation: CHAIN:NUM:STATE (HIE/HID/HIP, repeatable)")
    protonation.add_argument("--protonate", default=None, type=protonation_spec,
                             help="Protonate residues. \"all\" selects ASH/GLH/HIP for AMBER "
                                  "or ASPP/GLUP/HSP for CHARMM. Comma-separated list protonates "
                                  "specific residues: CHAIN:NUM[:STATE],... "
                                  "(e.g. --protonate all, --protonate H:66,K:50:GLUP). "
                                  "ACPYPE requires explicit CHAIN:NUM:STATE entries.")

    content = parser.add_argument_group("Content / behaviour")
    content.add_argument("--ignh", action="store_true",
                         help="Ignore input protein hydrogens in the RTP pipeline; "
                              "does not rebuild hydrogen coordinates")
    content.add_argument("--keep-all-hydrogens", dest="keep_all_hydrogens",
                         action="store_true",
                         help="Do not remove any hydrogen atoms from the "
                              "input (default OFF: HO1/HO2/HO3/HO4/HO6 at "
                              "glycosidic linkage sites are stripped and "
                              "their charge is redistributed onto the linked "
                              "O — matches the CHARMM RTP template for a "
                              "formed glycosidic bond). Use when the input "
                              "has a free reducing end that must keep its H, "
                              "or when charges must round-trip untouched. "
                              "WARNING: at a real glycosidic linkage this "
                              "produces an over-valent O (H + neighbour C "
                              "bonded to the same O); grompp may complain "
                              "and the resulting energy is chemically wrong. "
                              "Use only when you know why.")
    content.add_argument("--no-infer-conect", dest="no_infer_conect",
                         action="store_true",
                         help="Skip automatic CONECT inference. By default "
                              "missing SS/glycosidic/glycosylation bonds are "
                              "perceived from coordinates before topology build.")
    content.add_argument("--merge", action="store_true",
                         help="Merge all chains into single moleculetype")

    mode = parser.add_argument_group("Pipeline mode")
    mode.add_argument("--acpype", action="store_true",
                      help="Use ACPYPE pipeline (AMBER14+GLYCAM -> ParmEd -> GROMACS). "
                           "Handles mixed 1-4 scaling via [ pairs_nb ].")

    diag = parser.add_argument_group("Diagnostics")
    diag.add_argument("-v", "--verbose", action="store_true",
                      help="Verbose output")

    from dvbfixer.batch import add_runtime_help
    add_runtime_help(parser)
    return parser.parse_args(argv)
