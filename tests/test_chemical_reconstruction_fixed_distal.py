"""All-subset metadata compatibility; coordinate construction/scoring forbidden."""
from __future__ import annotations

from dataclasses import replace
from itertools import product

import pytest
from scripts import chemical_reconstruction_cycle_runner as runner
from scripts.chemical_reconstruction_all20_controls import authority_for
from scripts.chemical_reconstruction_cycle_contract_controls import prepare_cell as prepare_r0

from dvbfixer.chemical_reconstruction import (
    construction,
    cycle_initialization,
    cycle_solver,
    template_comparison,
)
from dvbfixer.chemical_reconstruction.contracts import Unit
from dvbfixer.chemical_reconstruction.cycle_contract import (
    constraint_request,
    plan_cycle_construction,
)
from dvbfixer.chemical_reconstruction.planar_port import (
    PlanarPortDeclaration,
    fixed_distal_planar_port_constraints,
    planar_port_constraints,
)
from dvbfixer.chemical_reconstruction.type_proven_port import TypeProvenPlanarPortDeclaration
from tests.test_chemical_reconstruction_cycle_runner import sandbox as sandbox


@pytest.fixture(autouse=True)
def forbid_construction(monkeypatch):
    import numpy as np
    import pdbfixer
    from scipy import optimize

    def forbidden(*args, **kwargs):
        pytest.fail('metadata-only fixed-distal test attempted construction/scoring')
    for module, name in (
        (runner, 'initialize_cycle_problem'), (runner, 'solve_cycle_plan'),
        (runner, 'propose'), (runner, 'seeded_heavy_baseline'), (runner, 'extract_reference'),
        (construction, 'propose'), (cycle_initialization, 'initialize_cycle_problem'),
        (cycle_solver, '_solve'), (template_comparison, 'seeded_heavy_baseline'),
        (np.linalg, 'solve'), (optimize, 'least_squares'), (pdbfixer, 'PDBFixer'),
    ):
        monkeypatch.setattr(module, name, forbidden)


def cell(system='1TIM', index=1):
    cohort, catalog = runner.check_pins()
    row = next(r for r in cohort['sources'] if r['id'] == system)
    profile = next(p for p in cohort['profiles'] if p['parent'] == 'PRO')
    mask = profile['masks'][index]
    source = runner.prepare_cell(row, profile, mask, catalog)
    return row, mask, catalog, source


def inputs():
    _, _, _, source = cell()
    proof = source.evidence['authority']['incoming_type_port']
    authority = authority_for('PRO', 'PRO', next(iter(source.request.targets)), {})
    return source, authority, proof['port_declaration'], proof['port_parameters']


@pytest.mark.parametrize(('system', 'index'), list(product(('1TIM', '1CRN', '2CI2'), range(7))))
def test_all_21_literal_masks_preserve_ownership_and_five_port_terms(system, index):
    row, mask, catalog, source = cell(system, index)
    assert {a.name for a in source.request.ownership.generated} == set(mask)
    assert len(source.extra) == 5
    proof = source.evidence['authority']['incoming_type_port']
    declaration = proof['port_declaration']
    assert type(declaration) is TypeProvenPlanarPortDeclaration
    assert declaration.incoming_proof.request.digest == source.request.digest
    assert proof['original_source_sha256'] == row['sha256']
    assert declaration.digest in source.extra[0].label
    effective = constraint_request(source.request, source.extra)
    assert effective.observations == source.request.observations
    assert effective.ownership == source.request.ownership
    assert effective.source_sha256 == source.request.source_sha256
    assert effective.connections == source.request.connections
    assert effective.constraints[-5:] == source.extra
    if 'CD' in mask:
        target = next(iter(source.request.targets))
        legacy_row = dict(row, residue_number=target.sequence_number, insertion_code=target.insertion_code)
        legacy_request, legacy_anchors, legacy_extra, legacy_proof = prepare_r0(legacy_row, mask, catalog)
        assert legacy_request.digest == source.request.digest
        assert runner.canonical((source.anchors, source.extra, proof)) == runner.canonical((legacy_anchors, legacy_extra, legacy_proof))
    else:
        assert proof['port_mode'] == 'source-proven-fixed-distal-v1'
        assert all(not set(q.atoms) & source.request.ownership.generated for q in source.extra)
        with pytest.raises(ValueError, match='generated-distal'):
            authority = authority_for('PRO', 'PRO', next(iter(source.request.targets)), {})
            planar_port_constraints(source.request, authority, declaration, proof['port_parameters'])


def test_all_five_fixed_terms_keep_original_atom_order_bounds_units_and_labels():
    source, authority, declaration, parameters = inputs()
    terms = fixed_distal_planar_port_constraints(source.request, authority, declaration, parameters)
    assert [q.kind.value for q in terms] == ['distance', 'angle', 'angle', 'angle', 'planarity']
    assert [tuple(a.name for a in q.atoms) for q in terms] == [
        ('C', 'N'), ('C', 'N', 'CD'), ('C', 'N', 'CA'), ('CD', 'N', 'CA'), ('N', 'C', 'CA', 'CD')]
    length = 10*float(parameters.rows[0][-2])
    assert (terms[0].lower, terms[0].upper, terms[0].unit) == (length-.10, length+.10, Unit.ANGSTROM)
    for term, row in zip(terms[1:4], parameters.rows[1:], strict=True):
        assert (term.lower, term.upper, term.unit) == (float(row[-2])-12., float(row[-2])+12., Unit.DEGREE)
    assert terms[4].lower is None and terms[4].upper == .05 and terms[4].unit == Unit.ANGSTROM
    assert all(q.label == 'real-planar-peptide-port:'+declaration.digest for q in terms)


def test_v1_caller_declared_type_cannot_enter_fixed_distal_route():
    source, authority, declaration, parameters = inputs()
    v1 = PlanarPortDeclaration(declaration.incoming, declaration.nitrogen, declaration.alpha, declaration.distal,
        declaration.atom_types, declaration.peptide_authority_digest, declaration.parameter_authority_digest)
    with pytest.raises(ValueError, match='source-proven-v2'):
        fixed_distal_planar_port_constraints(source.request, authority, v1, parameters)


@pytest.mark.parametrize('mutation', ['mobile', 'temporary', 'generated', 'element', 'occupancy', 'unit', 'link', 'identity', 'type', 'authority'])
def test_fixed_route_rejects_bad_port_without_broadening_legacy_gate(mutation):
    if mutation == 'generated':
        _, _, _, source = cell(index=0)
        proof = source.evidence['authority']['incoming_type_port']
        authority = authority_for('PRO', 'PRO', next(iter(source.request.targets)), {})
        with pytest.raises(ValueError, match='fixed-unit-occupancy'):
            fixed_distal_planar_port_constraints(source.request, authority, proof['port_declaration'], proof['port_parameters'])
        return
    source, authority, declaration, parameters = inputs()
    request = source.request
    cd = declaration.distal
    if mutation in {'mobile', 'temporary', 'generated'}:
        request = replace(request, ownership=replace(request.ownership, **{mutation: getattr(request.ownership, mutation) | {cd}}))
    elif mutation in {'element', 'occupancy', 'unit'}:
        changes = {'element': 'N'} if mutation == 'element' else {'occupancy': .5} if mutation == 'occupancy' else {'unit': Unit.NANOMETER}
        # Prepared source binding may reject before the helper; do not weaken it
        # merely to reach a redundant element/unit/occupancy check.
        with pytest.raises(ValueError):
            request = replace(request, observations=tuple(replace(o, **changes) if o.identity == cd else o for o in request.observations))
            fixed_distal_planar_port_constraints(request, authority, declaration, parameters)
        return
    elif mutation == 'link':
        request = replace(request, connections=tuple(c for c in request.connections if declaration.incoming not in {c.link.component_atom, c.link.other_atom}))
    elif mutation == 'identity':
        declaration = replace(declaration, distal=replace(cd, name='CG'))
    elif mutation == 'type':
        declaration = replace(declaration, atom_types=('C', 'N', 'XC', 'CA'))
    else:
        declaration = replace(declaration, peptide_authority_digest='0'*64)
    with pytest.raises(ValueError):
        fixed_distal_planar_port_constraints(request, authority, declaration, parameters)


def test_fixed_conflicts_remain_admission_findings_and_never_drop_port_terms():
    source, _, declaration, _ = inputs()
    # Force an explicit extra fixed-only contradiction, without mutating source or
    # moving the observed distal. Admission is metadata measurement, not a solver.
    impossible = replace(source.extra[0], lower=50., upper=51.)
    extra = (impossible, *source.extra[1:])
    admission = plan_cycle_construction(source.request, source.anchors, extra_constraints=extra)
    assert admission.status == 'refused' and 'fixed-constraint-conflict' in admission.reason
    effective = constraint_request(source.request, extra)
    assert effective.constraints[-5:] == extra
    assert declaration.distal not in effective.ownership.generated


def test_old_preflight_is_stale_and_amendment_is_explicitly_pinned(sandbox):
    assert runner.sha(runner.ADMISSION_AMENDMENT) == runner.ADMISSION_AMENDMENT_SHA256
    _, _, _, snapshot, _ = sandbox
    data = runner.read(snapshot)
    del data['admission_amendment_sha256']
    old = snapshot.parent/'old-preflight.json'
    runner.write(old, data)
    with pytest.raises(ValueError, match='stale'):
        runner.verify_preflight(old)
