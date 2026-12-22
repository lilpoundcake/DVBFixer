"""Build an isolated research package from allowlisted, byte-preserved definitions."""

import ast
import hashlib
import json
from pathlib import Path

PINS = Path("docs/research/rss-sources-2026-12-22.json")
HEAD = """import math, itertools, json, hashlib
from functools import cache, lru_cache
from itertools import islice, combinations
from io import StringIO
from pathlib import Path
from types import FunctionType, SimpleNamespace
import numpy as np
import gemmi
from scipy.optimize import minimize, linear_sum_assignment
from scipy.spatial.distance import cdist
from scipy.spatial.transform import Rotation
"""

# No import-time replay, dataset enumeration or alternative scorers.
LAYOUT = {
    "geometry": (
        """
from openmm import unit
from openmm.app import PDBFile
from dvbfixer.chemical_reconstruction.measurement import angle_degrees, satisfied, torsion_degrees
from dvbfixer.diagnose.chemistry import _PEPTIDE_ANGLE_RANGES
from dvbfixer.diagnose.geometry import VDW_RADII_ANGSTROM
from dvbfixer.domain.structure_identity import ComponentInstanceRef
from scripts.chemical_reconstruction_all20_controls import HEAVY_POLICY, authority_for
from scripts.chemical_reconstruction_carboxylate_state import SOURCES, carboxylate_parent
""",
        {
            "chemical_reconstruction_pdbfixer_recheck": "key",
            "chemical_reconstruction_geometry_comparison": "topology authority audit",
        },
    ),
    "panel": (
        """
from dvbfixer.diagnose.geometry import VDW_RADII_ANGSTROM
RADII = VDW_RADII_ANGSTROM
from dvbfixer.pdb_component_reconstruction import _format_generated_atom, update_master_counts
""",
        {
            "compare_branched_completion": "sha",
            "probe_public_branch_panel": "records key xyz",
            "probe_crystal_colony": "xray_cell crystal_images",
            "probe_grid_strict": "inventory image_gap",
            "probe_arg_coverage": "NAMES clear_indices",
            "pilot_arg_plane": "offset",
            "trial_transfer": "validate_frame",
            "chemical_reconstruction_backbone_file": "insert_atoms",
        },
    ),
    "light": (
        """
from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
from dvbfixer.protein_completion.links import parse_declared_links
from .geometry import authority
from .panel import NAMES, RADII
""",
        {
            "pilot_arg_h": "CH2 PARENTS HEAVY unit place",
            "light_arg": "H MOVING AXIS METALS LIMIT WEIGHT STANDARD identity validate_links environment kinematics objective optimize",
        },
    ),
    "baseline": (
        """
from dvbfixer.chemical_reconstruction.measurement import torsion_degrees
from . import light, panel
from .panel import validate_frame
""",
        {"light_arg_seed": "axes seed angles"},
    ),
    "ccd_fast": (
        """
from . import geometry, baseline, light, panel
from .panel import insert_atoms
""",
        {"ccd_fast": "_bind _grid search"},
    ),
    "rank": (
        """
from .panel import records, key, xyz, sha, clear_indices
from . import light
""",
        {"trial_arg_combined": "TRAIN TRAIN_SHA checked", "pilot_contacts": "EDGES atoms features"},
    ),
    "contact_rank": (
        """
from .light import PARENTS, place
from . import rank as old
""",
        {"contact_rank": "ARMS AA SIDE acceptors matching compatible contacts evaluate"},
    ),
    "ten_grid": (
        """
from . import ccd_fast as fast, rank, contact_rank, panel as strict
""",
        {"contact_fast": "weights", "ten_grid": "Template first_ten search"},
    ),
    "ten_kernel": (
        """
from . import light
from .ccd_fast import _bind
""",
        {"ten_kernel": "_cross _kinematics objective"},
    ),
    "ten_combined": (
        """
from . import ccd_fast, ten_grid, ten_kernel
""",
        {"ten_combined": "build search"},
    ),
}


def sources():
    return {
        name: hashlib.sha256(Path(f"scripts/{name}.py").read_bytes()).hexdigest()
        for _, modules in LAYOUT.values()
        for name in modules
    }


def extract(text, names):
    lines = text.splitlines(keepends=True)
    selected = {}
    for node in ast.parse(text).body:
        if isinstance(node, (ast.ClassDef, ast.FunctionDef)):
            name = node.name
            start = min([node.lineno, *(d.lineno for d in node.decorator_list)])
        elif (
            isinstance(node, ast.Assign)
            and len(node.targets) == 1
            and isinstance(node.targets[0], ast.Name)
        ):
            name = node.targets[0].id
            start = node.lineno
        else:
            continue
        if name in names:
            if name in selected:
                raise ValueError(f"duplicate {name}")
            selected[name] = "".join(lines[start - 1 : node.end_lineno])
    if set(names) != selected.keys():
        raise ValueError(set(names) - selected.keys())
    return "\n".join(selected[n] for n in names)


def build(root):
    pins = json.loads(PINS.read_bytes())
    if pins != sources():
        raise ValueError("source digest mismatch")
    package = root / "rss_local"
    package.mkdir()
    (package / "__init__.py").touch()
    digests = {}
    for dest, (header, modules) in LAYOUT.items():
        parts = [HEAD, header]
        for module, names in modules.items():
            raw = Path(f"scripts/{module}.py").read_bytes()
            if hashlib.sha256(raw).hexdigest() != pins[module]:
                raise ValueError("changed source")
            parts.append(extract(raw.decode(), names.split()))
        path = package / f"{dest}.py"
        path.write_text("\n".join(parts))
        digests[dest] = hashlib.sha256(path.read_bytes()).hexdigest()
    return digests
