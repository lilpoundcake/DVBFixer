from pathlib import Path

from scripts.chemical_reconstruction_geometry_comparison import audit, topology
from scripts.chemical_reconstruction_singleton_lattice import search_singleton


def test_ca_lattice_distinguishes_budget_success_and_incompatible_fixed_anchors():
    path = str(Path(__file__).parent/"fixtures/protein_context/1UBQ.pdb")
    site = ("A", "42", "")
    coords, _, _ = topology(path)
    fixed = {k: v for k, v in coords.items() if k != (*site, "CA")}
    args = (path, "ARG", "ARG", site, "CA", fixed)
    proposal, details = search_singleton(*args, budget=1)
    assert proposal is None and details["status"] == "budget-exhausted"
    proposal, details = search_singleton(*args)
    assert details["status"] == "passed" and set(proposal) == {"CA"}
    assert not audit(path, "ARG", "ARG", site, proposal, fixed_context=fixed)
    fixed[*site, "N"] = (100., 100., 100.)
    proposal, details = search_singleton(*args)
    assert proposal is None and details["status"] == "no-feasible-lattice-point"
