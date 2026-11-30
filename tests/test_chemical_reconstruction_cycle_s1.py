"""S1 first slice: scalar projection and literal predicate tests, never new starts."""
from __future__ import annotations

import json
from dataclasses import asdict, replace
from pathlib import Path

import pytest

from dvbfixer.chemical_reconstruction import cycle_s1_admission as adapter
from dvbfixer.chemical_reconstruction.contracts import (
    ChemistryKind,
    Component,
    Constraint,
    ConstraintKind,
    Observation,
    Unit,
)
from dvbfixer.chemical_reconstruction.cycle_contract import compile_cycle_problem
from dvbfixer.chemical_reconstruction.cycle_s1_admission import (
    audit_s1_admission,
    compile_s1_admission,
)
from dvbfixer.chemical_reconstruction.cycle_s1_contract import (
    LEDGER_SHA256,
    PROFILE_SHA256,
    S1Admission,
    S1Label,
)
from dvbfixer.chemical_reconstruction.cycle_s1_shape import (
    audit_face_geometry,
    audit_planar_embedding,
)
from dvbfixer.chemical_reconstruction.cycle_solve_plan import record_bytes
from dvbfixer.chemical_reconstruction.cycle_topology_graph import (
    GraphBlock,
    enumerate_plane_embeddings,
)
from dvbfixer.chemical_reconstruction.cycle_topology_plan import compile_cycle_topology_plan
from dvbfixer.chemical_reconstruction.research_decode import decode_research_record
from dvbfixer.domain.structure_identity import ComponentInstanceRef, ExactAtomRef
from tests.test_chemical_reconstruction_cycle_contract import mapped_graph, source_case

ROOT = Path(__file__).parents[1]
LEDGER = json.loads((ROOT/'docs/plans/chemical-reconstruction-topology-s1-controls-v1.json').read_bytes())
INPUTS = LEDGER['literal_audit_inputs']


def source_plan(name='PHE', mask=None):
    # Existing external synthetic observations/authority only, no new proposer.
    source, anchors = source_case(name, mask)
    problem = compile_cycle_problem(source, anchors)
    topology = compile_cycle_topology_plan(problem)
    return problem, topology, compile_s1_admission(problem, topology)


@pytest.mark.parametrize('row', INPUTS, ids=[r['id'] for r in INPUTS])
def test_frozen_literal_predicate_inputs_only(row):
    points = tuple(tuple(p) for p in row['points'])
    faces = tuple(tuple(f) for f in row['face_walks'])
    raw = audit_face_geometry(points, faces, scale=1.)
    rounded = audit_face_geometry(tuple(tuple(float(format(v, '.3f')) for v in p) for p in points), faces, scale=1.)
    for name, expected in row['expected_predicates'].items():
        report = rounded if name.startswith('rounded_') else raw
        name = name.removeprefix('rounded_').removeprefix('raw_')
        assert getattr(report, name) is expected


def test_valid_shared_edge_is_not_a_collision_and_partial_interior_overlap_rejects():
    # Literal INPUT squares, no chemical metric or constructor qualification.
    points = ((0.,0.), (1.,0.), (1.,1.), (0.,1.), (2.,0.), (2.,1.))
    report = audit_face_geometry(points, ((0,1,2,3), (1,4,5,2)), scale=1.)
    assert report.passed and report.disjoint_face_interiors
    overlapping = ((0.,0.), (2.,0.), (2.,2.), (0.,2.), (1.,1.), (3.,1.), (3.,3.), (1.,3.))
    report = audit_face_geometry(overlapping, ((0,1,2,3), (4,5,6,7)), scale=1.)
    assert report.full_face_halfspaces and report.nonincident_crossing
    assert not report.strict_face_containment and not report.disjoint_face_interiors and not report.passed


def test_adjacent_collinear_overlap_and_undeclared_contact_rejected():
    report = audit_face_geometry(((0.,0.),(2.,0.),(1.,0.),(0.,1.)), ((0,1,2,3),), scale=1.)
    assert report.adjacent_edge_overlap and not report.passed
    report = audit_face_geometry(((0.,0.),(1.,0.),(0.,1.),(1.,0.),(2.,0.),(2.,1.)),
                                 ((0,1,2),(3,4,5)), scale=1.)
    assert report.nonincident_crossing and report.vertex_coincidence and not report.passed


def test_real_face_proof_node_order_and_orientation_not_guessed():
    row = INPUTS[0]
    points = tuple(tuple(p) for p in row['points'])
    block = GraphBlock((0,1,2,3,4,5), ((0,1),(0,5),(1,2),(2,3),(3,4),(4,5)))
    embedding = enumerate_plane_embeddings(block).embeddings[0]
    assert audit_planar_embedding(block, embedding, points, scale=1., orientation=-1).passed
    assert not audit_planar_embedding(block, embedding, points, scale=1., orientation=1).passed
    with pytest.raises(ValueError):
        audit_planar_embedding(block, embedding, points[:-1], scale=1., orientation=-1)


@pytest.mark.parametrize('bad', [float('nan'),float('inf'),True,1e6])
def test_shape_input_numeric_representation_is_bounded(bad):
    with pytest.raises(ValueError):
        audit_face_geometry(((0.,0.),(1.,0.),(0.,bad)), ((0,1,2),), scale=1.)


@pytest.mark.parametrize('orientation,scale', [(True,1.),(0,1.),(1,0.),(1,float('nan')),(1,1e-300)])
def test_no_orientation_coercion_or_underflow_scale(orientation, scale):
    with pytest.raises(ValueError):
        audit_face_geometry(((0.,0.),(1.,0.),(0.,1.)), ((0,1,2),), scale=scale, orientation=orientation)


@pytest.mark.parametrize('name', ['PHE','TYR','TRP'])
def test_source_scalar_views_and_complete_labels_without_coordinates(name):
    problem, topology, plan = source_plan(name)
    assert plan.status == 'metadata-admitted'
    audit_s1_admission(problem, topology, plan)
    assert not plan.coordinates_produced and not plan.geometry_approved
    assert not plan.constructor_approved and not plan.md_ready and not plan.production_enabled
    assert plan.context.observations is problem.source.observations
    assert plan.context.connections is problem.source.connections
    assert plan.context.generated == problem.coverage.variables
    assert plan.context.anchors == problem.anchors
    assert plan.context.unassessed_context == problem.coverage.unassessed_context
    assert len(plan.labels) == 2*plan.candidate_count
    assert plan.placement_labels == tuple((s,k) for s in (1,-1) for k in range(4))
    if name == 'TRP':
        assert plan.candidate_count == 3
        assert sum(r.status == 'unsupported-face' for r in plan.labels) == 4
    assert [t.index for t in plan.context.coverage if t.kind == 'constraint'] == list(range(len(plan.context.constraints)))
    assert all(t.placement == 'rigid-constant' for t in plan.context.coverage if t.intrinsic)
    wire = record_bytes(plan.intrinsic)
    # observations_digest is permitted, observations/positions themselves are not.
    assert 'observations' not in asdict(plan.intrinsic)
    assert b'ideal_position' not in wire and b'"position"' not in wire
    assert not hasattr(plan.context, 'source') and not hasattr(plan, 'starts')


@pytest.mark.parametrize('name,mask,reason', [('PHE',('CD1',),'partially-observed'),
                                           ('PRO',('CB','CG','CD'),'unsupported-planar-authority')])
def test_profile_unsupported_is_not_chemical_failure(name, mask, reason):
    problem, topology, plan = source_plan(name, mask)
    assert plan.status == 'unsupported-profile' and reason in plan.reasons[0]
    assert not plan.labels and plan.intrinsic is None and plan.context is None
    audit_s1_admission(problem, topology, plan)


def test_two_generated_islands_and_full_far_opaque_D_d_context():
    source, anchors = source_case('PHE', ('CB','CG','CD1','CD2','CE1','CE2','CZ','O'))
    context = tuple(ComponentInstanceRef(1, chain, '900') for chain in ('D','d'))
    observed = tuple(Observation(ExactAtomRef(c, 'Q'), 'C', (100.,100.,100.), Unit.ANGSTROM) for c in context)
    source = replace(source, components=(*source.components, *(Component(c, ChemistryKind.UNKNOWN) for c in context)),
                     observations=(*source.observations, *observed))
    problem = compile_cycle_problem(source, anchors)
    topology = compile_cycle_topology_plan(problem)
    plan = compile_s1_admission(problem, topology)
    assert len(topology.generated_islands) == 2 and plan.status == 'metadata-admitted'
    assert {a.name for a in plan.context.generated}-set(a.identity.name for a in plan.intrinsic.atoms) == {'CB','O'}
    pairs = {(plan.context.point_order[a],plan.context.point_order[b]) for a,b in plan.context.separation_pairs}
    for o in observed:
        assert sum(o.identity in p for p in pairs) == len(plan.context.generated)
    assert all(c in plan.context.unassessed_context for c in context)
    audit_s1_admission(problem, topology, plan)


def test_normalized_units_and_source_deferred_constraints_keep_original_indices():
    source, anchors = source_case('PHE')
    target = next(iter(source.targets))
    q = Constraint(ConstraintKind.EXCLUSION, tuple(ExactAtomRef(target,n) for n in ('N','CZ')),
                   Unit.NANOMETER, .01, 2., label='source-only-unit-control')
    source = replace(source, constraints=(*source.constraints,q))
    problem = compile_cycle_problem(source, anchors)
    topology = compile_cycle_topology_plan(problem)
    plan = compile_s1_admission(problem, topology)
    index = len(source.constraints)-1
    assert index not in plan.intrinsic.constraint_indices
    assert plan.context.constraints[index].unit == Unit.ANGSTROM
    assert plan.context.constraints[index].lower == .1 and plan.context.constraints[index].upper == 20.
    term = next(t for t in plan.context.coverage if t.kind == 'constraint' and t.index == index)
    assert not term.intrinsic and term.placement == 'source-dependent'
    assert term.inequality_count == 2


def test_internal_ordered_stereo_unsupported_not_projected_to_zero():
    source, anchors = source_case('TRP')
    target = next(iter(source.targets))
    q = Constraint(ConstraintKind.STEREO_FRAME, tuple(ExactAtomRef(target,n) for n in ('CD2','CG','CE2','CE3')),
                   Unit.DIMENSIONLESS, orientation=1, minimum_volume=.05, label='internal-nonzero-stereo')
    problem = compile_cycle_problem(replace(source,constraints=(*source.constraints,q)), anchors)
    topology = compile_cycle_topology_plan(problem)
    plan = compile_s1_admission(problem, topology)
    assert plan.status == 'unsupported-profile' and plan.reasons == ('s1-internal-nonzero-ordered-stereo',)


def test_profile_resource_pins_are_the_prospective_freeze():
    import hashlib
    assert hashlib.sha256((ROOT/'docs/plans/chemical-reconstruction-topology-s1-v1.md').read_bytes()).hexdigest() == PROFILE_SHA256
    assert hashlib.sha256((ROOT/'docs/plans/chemical-reconstruction-topology-s1-controls-v1.json').read_bytes()).hexdigest() == LEDGER_SHA256


def test_ideal_frame_does_not_enter_numeric_view_or_choose_labels():
    source, anchors = source_case('PHE')
    component = next(c for c in source.components if c.identity in source.targets)
    # Proper half-turn, sign changes exact: no rotation/translation fit or new pose.
    graph = component.resolved.graph
    graph = replace(graph, atoms=tuple(replace(a, ideal_position=(-a.ideal_position[0],-a.ideal_position[1],a.ideal_position[2]))
                                      for a in graph.atoms))
    other = mapped_graph(source,graph)
    views = []
    for request in (source,other):
        problem = compile_cycle_problem(request,anchors)
        plan = compile_s1_admission(problem,compile_cycle_topology_plan(problem))
        values = asdict(plan.intrinsic)
        values.pop('binding')
        views.append((values,plan.labels))
    assert views[0] == views[1]


def test_compile_and_readback_with_numerical_engines_and_old_proposers_disabled(monkeypatch):
    import numpy as np
    import pdbfixer
    from scipy import optimize

    from dvbfixer.chemical_reconstruction import (
        construction,
        cycle_initialization,
        cycle_solver,
        cycle_topology_graph,
    )

    problem, topology, _ = source_plan('TRP')
    def forbidden(*args, **kwargs):
        pytest.fail('S1 scalar transport invoked a constructor/numerical engine')
    for module,name in ((np.linalg,'solve'),(optimize,'minimize'),(optimize,'least_squares'),(pdbfixer,'PDBFixer'),
        (construction,'propose'),(cycle_initialization,'initialize_cycle_problem'),(cycle_solver,'_solve'),
        (cycle_topology_graph,'enumerate_plane_embeddings')):
        monkeypatch.setattr(module,name,forbidden)
    plan = compile_s1_admission(problem,topology)
    wire = record_bytes(plan)
    restored = decode_research_record(wire,S1Admission)
    monkeypatch.setattr(adapter,'compile_s1_admission',forbidden)
    audit_s1_admission(problem,topology,restored)
    assert record_bytes(restored) == wire


@pytest.mark.parametrize('field', ['ideal_position','source','positions','starts','accepted_intrinsic'])
def test_forbidden_payload_fields_rejected(field):
    _, _, plan = source_plan()
    data = json.loads(record_bytes(plan))
    data['intrinsic'][field] = []
    with pytest.raises(ValueError):
        decode_research_record(json.dumps(data).encode(),S1Admission)


@pytest.mark.parametrize('mutation', ['digest','observation','pair','coverage','metric','label','mask','face','constant'])
def test_saved_projection_semantic_tampering_fails(mutation):
    problem, topology, plan = source_plan('TRP')
    with pytest.raises(ValueError):
        if mutation == 'digest':
            bad = replace(plan,binding=replace(plan.binding,source_digest='0'*64))
        elif mutation == 'observation':
            o = plan.context.observations[0]
            context = replace(plan.context,observations=(replace(o,position=(100.,100.,100.)),*plan.context.observations[1:]))
            bad = replace(plan,context=context)
        elif mutation == 'pair':
            bad = replace(plan,context=replace(plan.context,separation_pairs=plan.context.separation_pairs[:-1],
                coverage=plan.context.coverage[:-1]))
        elif mutation == 'coverage':
            bad = replace(plan,context=replace(plan.context,coverage=tuple(reversed(plan.context.coverage))))
        elif mutation == 'metric':
            m = plan.intrinsic.metrics[0]
            bad = replace(plan,intrinsic=replace(plan.intrinsic,metrics=(replace(m,target=m.target+.01),*plan.intrinsic.metrics[1:])))
        elif mutation == 'label':
            bad = replace(plan,labels=tuple(reversed(plan.labels)))
        elif mutation == 'mask':
            bad = replace(plan,context=replace(plan.context,generated=plan.context.generated[:-1]))
        elif mutation == 'face':
            bad = replace(plan,intrinsic=replace(plan.intrinsic,embeddings=tuple(reversed(plan.intrinsic.embeddings))))
        else:
            first = plan.context.coverage[0]
            bad = replace(plan,context=replace(plan.context,coverage=(replace(first,placement='source-dependent'),*plan.context.coverage[1:])))
        audit_s1_admission(problem,topology,bad)


def test_pair_budget_refuses_without_a_truncated_view(monkeypatch):
    problem, topology, _ = source_plan()
    monkeypatch.setattr(adapter,'MAX_SCALARS',2)
    plan = compile_s1_admission(problem,topology)
    assert plan.status == 'work-refused' and 'source-residual-budget' in plan.reasons[0]
    assert plan.context is None and plan.intrinsic is None and not plan.labels


@pytest.mark.parametrize('candidate,orientation', [(16,1),(False,1),(0,True),(0,0)])
def test_label_bounds_and_exact_integer_tokens(candidate,orientation):
    with pytest.raises(ValueError):
        S1Label(candidate,orientation,'metadata-only',1,1)
