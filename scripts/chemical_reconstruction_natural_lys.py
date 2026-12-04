"""Private natural-damage gate on every incomplete LYS in a pinned source."""
import argparse
from pathlib import Path

from scripts.chemical_reconstruction_all20_controls import (
    FFBONDED, FFBONDED_SHA256, HEAVY_POLICY, audit_source_transport, authority_for,
    backbone_types, compile_peptide_request_plan, load_amide_authority,
    prepare_source, prepare_source_probe, select_interior_target,
)
from scripts.chemical_reconstruction_aromatic_inputs import pinned
from scripts.chemical_reconstruction_carboxylate_state import SOURCES, carboxylate_parent
from dvbfixer.chemical_reconstruction.conformer_search import audit_search_result, search_conformers
from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.staged_audit import audit_staged_result
from dvbfixer.chemical_reconstruction.staged_completion import complete_staged

PATH = Path("tests/fixtures/protein_context/5j13_selected.pdb")
PIN = "63154130ff3de95ab1a135154370ac91e07d8b776bb16067096c0c62c91e3106"
SITES = {
    ("A", "59"): ["CD", "CE", "NZ"],
    ("A", "95"): ["CD", "CE", "CG", "NZ"],
    ("A", "136"): ["CD", "CE", "CG", "NZ"],
    ("B", "161"): ["CD", "CE", "CG", "NZ"],
    ("B", "191"): ["CE", "NZ"],
}


def run(output, panel="5J13"):
    path, pin, sites = PATH, PIN, SITES
    if panel == "8CZ8":
        path = Path("tests/fixtures/8cz8/8cz8_t_u.pdb")
        pin = "68152013bb12d9a0a209e7b65dbe42fe284a7e86b563cfdc060585426f6e4d6b"
        sites = {("E", n): ["CD", "CE", "CG", "NZ"]
                 for n in "299 307 320 378 386 403 428 435 503 517 549".split()}
    source = pinned(path, pin)
    run_sites(output, source, pin, sites)


def run_sites(output, source, pin, sites):
    declarations = [(f"{c}-LYS{n}", c, n, "LYS", None, m) for (c, n), m in sites.items()]
    enrollment = [dict(chain=c, number=n, missing=m) for (c, n), m in sites.items()]
    return run_declared_sites(output, source, pin, declarations, enrollment)


def run_declared_sites(output, source, pin, declarations, enrollment):
    evidence = OwnedRun(output)
    evidence.write("enrollment.json", dict(source=pin, sites=enrollment))
    parameters = load_amide_authority(FFBONDED, expected_sha256=FFBONDED_SHA256)
    outcomes = {}
    for key, chain, number, name, exact, missing in declarations:
        state = outcomes[key] = {"stage": "source"}
        try:
            preparation = prepare_source(source)
            identity = exact or select_interior_target(source, name, chain=chain, number=number)
            parent_authority = carboxylate_parent(name) if name in SOURCES else None
            authority = authority_for(name, name, identity, {}, parent=parent_authority)
            if parent_authority is not None:
                state["derived_authority"] = parent_authority.state.authority.source
                state["polymer_charge"] = authority.state.graph.net_charge
                if authority.state.graph.net_charge != -1:
                    raise ValueError("derived internal carboxylate must carry charge -1")
            types = backbone_types(name)
            probe = prepare_source_probe(preparation, authority, withheld=frozenset())
            request = probe.request
            if sorted(a.name for a in request.ownership.generated) != missing:
                raise RuntimeError("natural-damage inventory drift")
            if not audit_source_transport(preparation, probe).passed:
                raise RuntimeError("natural source transport mismatch")
            state["stage"] = "heavy"
            plan = compile_peptide_request_plan(request, HEAVY_POLICY)
            roots = tuple(sorted(o.identity for o in request.observations if o.identity.component == identity))
            parent = search_conformers(request, plan, authority, roots)
            if parent.plan and audit_search_result(request, authority, parent):
                raise RuntimeError("selected heavy parent integrity failure")
            evidence.write(key+"-heavy.json", parent)
            if parent.selected_index is None:
                state.update(passed=False, reason=parent.reason)
                continue
            state["stage"] = "H"
            incoming = probe.real_peptide_partners[0]
            result = complete_staged(request, parent, authority, incoming, parameters, backbone_types=types)
            if audit_staged_result(request, parent, authority, incoming, parameters, types, result):
                raise RuntimeError("staged readback integrity failure")
            evidence.write(key+"-H.json", result)
            state.update(passed=bool(result.audit and result.audit.passed), reason=result.reason)
        except ValueError as exc:
            state.update(passed=False, reason=str(exc))
    evidence.write("outcomes.json", outcomes)
    evidence.write("complete.json", dict(members=dict(evidence.members)))
    return outcomes


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--panel", choices=("5J13", "8CZ8"), default="5J13")
    run(**vars(parser.parse_args()))
