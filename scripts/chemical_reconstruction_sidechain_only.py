"""Private heavy-only sidechain proposal. Never infers terminal H or peptide bonds."""
from dataclasses import replace

import numpy as np
from scipy.optimize import least_squares
from scripts.chemical_reconstruction_all20_controls import (
    HEAVY_POLICY,
    audit_source_transport,
    authority_for,
    compile_peptide_request_plan,
    prepare_source_probe,
)
from scripts.chemical_reconstruction_carboxylate_state import SOURCES, carboxylate_parent

from dvbfixer.chemical_reconstruction.candidate_audit import measure_additions
from dvbfixer.chemical_reconstruction.conformer_search import audit_search_result, search_conformers
from dvbfixer.chemical_reconstruction.contracts import Observation, Unit


def fit_singleton(request, authority, plan):
    """Local proper rotation followed by one generated-only distance fit."""
    atom, = request.ownership.generated
    graph = authority.state.graph
    ideal = {a.name: np.array(a.ideal_position) for a in graph.atoms if a.element not in {"H", "D"}}
    fixed = {o.identity.name: np.array(o.position) for o in request.observations if o.identity.component == atom.component}
    adjacency = {name: set() for name in ideal}
    for bond in graph.bonds:
        if bond.atom1 in ideal and bond.atom2 in ideal:
            adjacency[bond.atom1].add(bond.atom2)
            adjacency[bond.atom2].add(bond.atom1)
    shell = {atom.name}
    for _ in range(len(ideal)):
        shell |= {n for a in shell for n in adjacency[a]}
        names = sorted(shell & fixed.keys())
        local = np.array([ideal[n] for n in names])
        observed = np.array([fixed[n] for n in names])
        if len(names) >= 3 and min(np.linalg.matrix_rank(p-p.mean(axis=0)) for p in (local, observed)) >= 2:
            break
    else:
        raise ValueError("singleton needs non-collinear local anchors")
    u, _, vt = np.linalg.svd((local-local.mean(axis=0)).T @ (observed-observed.mean(axis=0)))
    rotation = u @ np.diag([1., 1., np.linalg.det(u @ vt)]) @ vt
    start = (ideal[atom.name]-local.mean(axis=0)) @ rotation + observed.mean(axis=0)
    near = adjacency[atom.name]
    metrics = sorted((near | {n for a in near for n in adjacency[a]}) & fixed.keys())
    centers = np.array([fixed[n] for n in metrics])
    distances = np.array([np.linalg.norm(ideal[n]-ideal[atom.name]) for n in metrics])
    weights = np.array([2. if n in near else 1. for n in metrics])

    def residual(point):
        return np.r_[weights*(np.linalg.norm(point-centers, axis=1)-distances), .02*(point-start)]

    solved = least_squares(residual, start, max_nfev=200)
    if not solved.success or not np.isfinite(solved.x).all():
        raise ValueError("singleton distance fit did not converge")
    element = next(a.element for a in graph.atoms if a.name == atom.name)
    raw = Observation(atom, element, tuple(map(float, solved.x)), Unit.ANGSTROM)
    rounded = replace(raw, position=tuple(round(v, 3) for v in raw.position))
    for point in (raw, rounded):
        audit = measure_additions(request, plan, (point,))
        if not audit.passed:
            raise ValueError(f"singleton failed geometry: {audit.findings}")
    return (raw,), (rounded,)


def sidechain_site(preparation, identity, name, state, mask, evidence, *, research_selector=None, research_axis_site=None,
                   fixed_cb_axis=True):
    if set(mask) & {"N", "CA", "C", "O", "OXT"}:
        raise ValueError("sidechain-only mask required")
    parent = carboxylate_parent(name) if name in SOURCES else None
    authority = authority_for(name, state, identity, {}, parent=parent)
    probe = prepare_source_probe(preparation, authority, withheld=frozenset(), sidechain_only=True)
    request = probe.request
    if sorted(a.name for a in request.ownership.generated) != sorted(mask) or not audit_source_transport(preparation, probe).passed:
        raise ValueError("source binding or sidechain mask mismatch")
    plan = compile_peptide_request_plan(request, HEAVY_POLICY)
    roots = tuple(sorted(o.identity for o in request.observations if o.identity.component == identity))
    site = identity.chain_id, identity.sequence_number, identity.insertion_code
    branch_axis = fixed_cb_axis and (research_axis_site is None or site == research_axis_site) and (name, frozenset(mask)) in {
        ("VAL", frozenset(("CG1", "CG2"))), ("THR", frozenset(("OG1", "CG2"))),
    }
    if branch_axis:
        # CB remains observed and on the rotation axis (never in the moving set).
        roots = tuple(a for a in roots if a.name != "CB")
    result = search_conformers(request, plan, authority, roots)
    if result.plan and audit_search_result(request, authority, result):
        raise RuntimeError("grid integrity failure")
    evidence.update(peptide_neighbours=len(probe.real_peptide_partners), primary=result.reason)
    if branch_axis:
        evidence["fixed_cb_grid"] = dict(
            attempted=len(result.attempts), feasible=sum(a.selectable for a in result.attempts),
            selected=result.selected_index,
        )
    if result.selected_index is not None:
        attempt = result.attempts[result.selected_index]
        if research_selector is not None:
            index = research_selector(request, result, identity, name, mask)
            attempt = result.attempts[index]
            if not attempt.selectable:
                raise ValueError("research selector returned an infeasible candidate")
        evidence["method"] = "primary-grid"
        return attempt.raw.additions, attempt.rounded.additions
    if len(mask) != 1:
        raise ValueError(result.reason)
    evidence["method"] = "local-singleton"
    return fit_singleton(request, authority, plan)
