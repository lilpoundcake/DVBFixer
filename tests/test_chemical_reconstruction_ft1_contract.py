"""FT1 first slice: metadata and PROVIDED literal audit inputs, never a seed."""
from __future__ import annotations

import json
import math
from dataclasses import replace
from itertools import combinations
from pathlib import Path

import pytest

from dvbfixer.chemical_reconstruction import cycle_ft1_plan as planner
from dvbfixer.chemical_reconstruction.cycle_ft1_audit import (
    audit_child_transport,
    audit_ft1_plan,
    audit_ft1_records,
    audit_local_face_points,
    audit_radius_evaluation,
    audit_radius_trace,
)
from dvbfixer.chemical_reconstruction.cycle_ft1_contract import (
    LEDGER_SHA256,
    PROFILE_SHA256,
    FT1AuditRecords,
    FT1FamilyPlan,
    FT1Label,
    FT1PlacedPoint,
    FT1RadiusEvaluation,
    FT1RadiusTrace,
    FT1Transport,
)
from dvbfixer.chemical_reconstruction.cycle_ft1_plan import compile_ft1_plan
from dvbfixer.chemical_reconstruction.cycle_s1_intrinsic_contract import (
    IntrinsicMetric,
    IntrinsicResult,
    geometric_intrinsic_problem,
    source_intrinsic_problem,
)
from dvbfixer.chemical_reconstruction.cycle_solve_plan import record_bytes
from dvbfixer.chemical_reconstruction.cycle_topology_graph import GraphBlock
from dvbfixer.chemical_reconstruction.research_decode import decode_research_record

ROOT = Path(__file__).parents[1]
LEDGER = json.loads((ROOT/'docs/plans/chemical-reconstruction-intrinsic-face-tree-controls-v1.json').read_bytes())
OLD = json.loads((ROOT/LEDGER['inherited']['ledger']).read_bytes())
ROWS = OLD['intrinsic_scalar_controls']+LEDGER['additional_scalar_inputs']


def problem_for(row=ROWS[0]):
    block = GraphBlock(tuple(row['nodes']), tuple(tuple(e) for e in row['edges']))
    targets = {tuple(e):float(row['default_edge_target_angstrom']) for e in row['edges']}
    targets.update({tuple(r['atoms']):float(r['target_angstrom']) for r in row['edge_overrides']})
    metrics = [IntrinsicMetric('bond', e, targets[e]) for e in block.edges]
    overrides = {(min(r['atoms'][0],r['atoms'][2]),r['atoms'][1],max(r['atoms'][0],r['atoms'][2])):r['degree']
                 for r in row['angle_overrides']}
    for c in block.nodes:
        near = sorted(b if a == c else a for a,b in block.edges if c in {a,b})
        for a,b in combinations(near,2):
            if (a,c,b) in overrides:
                target = overrides[(a,c,b)]
            elif 'all_neighbour_angle_degree' in row:
                target = row['all_neighbour_angle_degree']
            else:
                target = row['degree_two_angle_degree']
                if isinstance(target,dict):
                    target = target[str(c)]
            metrics.append(IntrinsicMetric('angle',(a,c,b),float(target)))
    return geometric_intrinsic_problem(block,tuple(metrics))


@pytest.mark.parametrize('row',ROWS,ids=[r['id'] for r in ROWS])
def test_frozen_graph_control_metadata_only(row,monkeypatch):
    problem = problem_for(row)
    def forbidden(*args,**kwargs):
        pytest.fail('metadata evaluated radius or constructed coordinates')
    for name in ('asin','sin','cos'):
        monkeypatch.setattr(math,name,forbidden)
    plan = compile_ft1_plan(problem)
    audit_ft1_plan(problem,plan)
    assert len(plan.labels) == 2*len(problem.embeddings)
    assert not plan.coordinates_produced and not plan.numerical_execution_ready
    assert not plan.geometry_approved and not plan.H_parent_approved and not plan.production_enabled
    assert not hasattr(plan,'points') and not hasattr(plan,'starts')
    if row['id'] == 'dual-cycle-K4':
        assert len(plan.labels) == 8 and all(t.status == 'unsupported-dual' for t in plan.trees)
    elif row['id'] == 'three-six-face-tree':
        assert len(plan.labels) == 16 and sum(t.status == 'tree-metadata-only' for t in plan.trees) == 1
        assert len(next(t for t in plan.trees if t.status == 'tree-metadata-only').faces) == 3
    elif row['id'] == 'inconsistent-triangle':
        assert plan.trees[0].status == 'target-polygon-refused'
        assert not plan.trees[0].faces[0].target_polygon
    else:
        assert any(t.status == 'tree-metadata-only' for t in plan.trees)
    if row['id'] == 'heterogeneous-six-six':
        tree = next(t for t in plan.trees if t.status == 'tree-metadata-only')
        assert all(set(f.lengths) == {1.35,1.45} for f in tree.faces)


def test_face_metrics_are_bound_to_edge_identity_and_original_exterior_gauge():
    problem = problem_for(ROWS[2])
    plan = compile_ft1_plan(problem)
    tree = next(t for t in plan.trees if t.status == 'tree-metadata-only')
    assert tree.faces[0].walk[:2] != problem.embeddings[tree.candidate].faces[problem.embeddings[tree.candidate].outer_face][:2]
    assert tree.faces[1].parent == tree.root
    assert tree.faces[1].shared_dart == (1,0)
    assert len({n for f in tree.faces for n in f.new_nodes}) == len(problem.block.nodes)


def test_source_projection_identity_and_no_observed_or_ideal_payload(monkeypatch):
    from tests.test_chemical_reconstruction_cycle_s1 import source_plan
    _,_,source = source_plan('TRP')
    problem = source_intrinsic_problem(source.intrinsic)
    monkeypatch.setattr(math,'asin',lambda *a: pytest.fail('source metadata evaluated a radius'))
    plan = compile_ft1_plan(problem)
    assert plan.scalar_origin_kind == 'source-bound-scalars'
    assert plan.scalar_input_digest == problem.digest
    assert b'"position"' not in record_bytes(plan) and b'ideal_position' not in record_bytes(plan)
    audit_ft1_plan(problem,plan)


def test_compile_and_independent_saved_readback_without_engines_or_producer(monkeypatch):
    import numpy as np
    import pdbfixer
    from scipy import optimize

    from dvbfixer.chemical_reconstruction import (
        cycle_s1_intrinsic,
        cycle_s1_intrinsic_geometry,
        cycle_topology_graph,
    )
    problem = problem_for(ROWS[6])
    def forbidden(*args,**kwargs):
        pytest.fail('FT1 contract called constructor or numeric engine')
    for obj,name in ((np.linalg,'solve'),(optimize,'minimize'),(pdbfixer,'PDBFixer'),
        (cycle_s1_intrinsic,'run_intrinsic'),(cycle_s1_intrinsic_geometry,'make_intrinsic_seed'),
        (cycle_topology_graph,'enumerate_plane_embeddings'),(math,'asin'),(math,'cos'),(math,'sin')):
        monkeypatch.setattr(obj,name,forbidden)
    plan = compile_ft1_plan(problem)
    data = record_bytes(plan)
    restored = decode_research_record(data,FT1FamilyPlan)
    monkeypatch.setattr(planner,'compile_ft1_plan',forbidden)
    monkeypatch.setattr(planner,'_tree',forbidden)
    audit_ft1_plan(problem,restored)
    assert record_bytes(restored) == data
    with pytest.raises(ValueError):
        decode_research_record(data,IntrinsicResult)


@pytest.mark.parametrize('mutation',['binding','kind','root','order','parent','dart','alias','length','maximum','polygon','dual','reason','label'])
def test_metadata_cache_tampering_is_rejected(mutation):
    problem = problem_for(ROWS[6])
    plan = compile_ft1_plan(problem)
    tree = next(t for t in plan.trees if t.status == 'tree-metadata-only')
    with pytest.raises(ValueError):
        if mutation == 'binding':
            bad = replace(plan,scalar_input_digest='0'*64)
        elif mutation == 'kind':
            bad = replace(plan,scalar_origin_kind='source-bound-scalars')
        elif mutation == 'label':
            bad = replace(plan,labels=tuple(reversed(plan.labels)))
        else:
            if mutation == 'root':
                tree = replace(tree,root=tree.faces[-1].index)
            elif mutation == 'order':
                tree = replace(tree,faces=tuple(reversed(tree.faces)))
            elif mutation == 'dual':
                tree = replace(tree,dual=())
            elif mutation == 'reason':
                tree = replace(tree,reason='fake-pass')
            else:
                face = tree.faces[-1]
                if mutation == 'parent':
                    face = replace(face,parent=face.index)
                elif mutation == 'dart':
                    face = replace(face,shared_dart=tuple(reversed(face.shared_dart)))
                elif mutation == 'alias':
                    face = replace(face,new_nodes=())
                elif mutation == 'length':
                    face = replace(face,lengths=(face.lengths[0]+.01,*face.lengths[1:]))
                elif mutation == 'maximum':
                    face = replace(face,maximum_edge_index=(face.maximum_edge_index+1)%len(face.walk))
                else:
                    face = replace(face,target_polygon=not face.target_polygon)
                tree = replace(tree,faces=(*tree.faces[:-1],face))
            bad = replace(plan,trees=tuple(tree if t.candidate == tree.candidate else t for t in plan.trees))
        audit_ft1_plan(problem,bad)


def supplied_evaluation(radius,lengths):
    # Checks at explicitly PROVIDED scalar R, not a bisection/root fixture generator.
    theta = tuple(2*math.asin(x/(2*radius)) for x in lengths)
    return FT1RadiusEvaluation(radius,theta,math.fsum(theta))


def test_partial_scalar_transcript_is_not_a_complete_radius_or_seed():
    problem = problem_for()
    plan = compile_ft1_plan(problem)
    face = plan.trees[0].faces[0]
    lo,hi = supplied_evaluation(face.lower_radius_bound,face.lengths),supplied_evaluation(face.upper_radius_bound,face.lengths)
    midpoint = supplied_evaluation(lo.radius+(hi.radius-lo.radius)/2,face.lengths)
    trace = FT1RadiusTrace(face.index,lo,hi,(midpoint,))
    assert audit_radius_trace(face,trace) == 'partial-scalar-record-only'
    records = FT1AuditRecords(plan.digest,0,1,(trace,))
    assert not records.geometry_approved and not records.numerical_execution_ready
    assert audit_ft1_records(problem,plan,records) == ('partial-scalar-record-only',)
    assert decode_research_record(record_bytes(records),FT1AuditRecords) == records
    with pytest.raises(ValueError):
        audit_radius_trace(face,replace(trace,midpoints=(midpoint,midpoint)))
    with pytest.raises(ValueError):
        audit_radius_trace(face,replace(trace,midpoints=(midpoint,)*64))
    with pytest.raises(ValueError):
        replace(trace,midpoints=(midpoint,)*65)


def test_centre_outside_refuses_bracket_without_building_points():
    problem = problem_for(ROWS[-1])
    face = compile_ft1_plan(problem).trees[0].faces[0]
    trace = FT1RadiusTrace(face.index,supplied_evaluation(face.lower_radius_bound,face.lengths),
                          supplied_evaluation(face.upper_radius_bound,face.lengths),())
    assert audit_radius_trace(face,trace) == 'bracket-refused-no-points'
    with pytest.raises(ValueError):
        audit_radius_trace(face,replace(trace,midpoints=(trace.upper,)))


def test_target_polygon_refusal_does_not_evaluate_asin(monkeypatch):
    face = compile_ft1_plan(problem_for(ROWS[4])).trees[0].faces[0]
    monkeypatch.setattr(math,'asin',lambda *a: pytest.fail('refused target polygon evaluated F'))
    with pytest.raises(ValueError):
        audit_radius_evaluation(face,FT1RadiusEvaluation(2.,(1.,1.,1.),3.))


def test_literal_circle_equations_only_not_full_root_or_assembly():
    # Literal square INPUT centred at origin. No FT1 constructor exists/called.
    row = dict(id='literal-square',nodes=[0,1,2,3],edges=[[0,1],[0,3],[1,2],[2,3]],
               default_edge_target_angstrom=1.4142135623730951,edge_overrides=[],all_neighbour_angle_degree=90,angle_overrides=[])
    problem = problem_for(row)
    face = compile_ft1_plan(problem).trees[0].faces[0]
    evaluation = supplied_evaluation(1.,face.lengths)
    # Map literal positions to the actual directed facial walk, not atom names.
    points = ((1.,0.),(0.,1.),(-1.,0.),(0.,-1.))
    audit_local_face_points(face,evaluation,1,points)
    with pytest.raises(ValueError):
        audit_local_face_points(face,evaluation,1,((1.001,0.),*points[1:]))
    with pytest.raises(ValueError):
        audit_radius_evaluation(face,replace(evaluation,total=evaluation.total+.001))


def literal_transport():
    row = dict(id='two-literal-triangles',nodes=[0,1,2,3],edges=[[0,1],[0,2],[0,3],[1,2],[1,3]],
               default_edge_target_angstrom=1.,edge_overrides=[],all_neighbour_angle_degree=60,angle_overrides=[])
    problem = problem_for(row)
    plan = compile_ft1_plan(problem)
    tree = next(t for t in plan.trees if t.status == 'tree-metadata-only')
    assert tuple(f.walk for f in tree.faces) == ((0,1,3),(0,2,1))
    # Literal validator INPUTS only, not a root/assembly generated from metrics.
    prefix = (FT1PlacedPoint(0,(0.,0.)),FT1PlacedPoint(1,(1.,0.)),FT1PlacedPoint(3,(.5,.8660254037844386)))
    local = ((0.,0.),(.5,-.8660254037844386),(1.,0.))
    record = FT1Transport(tree.faces[1].index,prefix,local,local,(1.,0.,0.,1.),1.)
    return problem,plan,tree.candidate,record


def test_literal_child_transport_and_prefix_not_a_seed():
    problem,plan,candidate,record = literal_transport()
    audit_child_transport(problem,plan,candidate,1,record)
    records = FT1AuditRecords(plan.digest,candidate,1,transports=(record,))
    assert audit_ft1_records(problem,plan,records) == ('provided-transport-equations-only',)
    assert decode_research_record(record_bytes(records),FT1AuditRecords) == records


@pytest.mark.parametrize('mutation',['shared','prefix','reflection','scale','point','orientation','face'])
def test_provided_transport_tampering_fails(mutation):
    problem,plan,candidate,record = literal_transport()
    with pytest.raises(ValueError):
        orientation = 1
        if mutation == 'shared':
            record = replace(record,transformed_points=((.001,0.),*record.transformed_points[1:]))
        elif mutation == 'prefix':
            record = replace(record,prefix=record.prefix[:-1])
        elif mutation == 'reflection':
            record = replace(record,rotation=(1.,0.,0.,-1.))
        elif mutation == 'scale':
            record = replace(record,scale=1.+1e-7)
        elif mutation == 'point':
            record = replace(record,transformed_points=(record.transformed_points[0],(.6,-.8),record.transformed_points[2]))
        elif mutation == 'orientation':
            orientation = -1
        else:
            record = replace(record,face=plan.trees[candidate].root)
        audit_child_transport(problem,plan,candidate,orientation,record)


@pytest.mark.parametrize('value',[True,float('nan'),float('inf'),0.,-1.])
def test_provided_radius_representation(value):
    with pytest.raises(ValueError):
        FT1RadiusEvaluation(value,(1.,1.,1.),3.)


@pytest.mark.parametrize('candidate,orientation',[(False,1),(16,1),(0,True),(0,0)])
def test_exact_label_tokens(candidate,orientation):
    with pytest.raises(ValueError):
        FT1Label(candidate,orientation,'tree-metadata-only')


def test_profile_pins_and_old_reader_separation():
    import hashlib
    assert hashlib.sha256((ROOT/LEDGER['profile']).read_bytes()).hexdigest() == PROFILE_SHA256
    assert hashlib.sha256((ROOT/'docs/plans/chemical-reconstruction-intrinsic-face-tree-controls-v1.json').read_bytes()).hexdigest() == LEDGER_SHA256
    plan = compile_ft1_plan(problem_for())
    data = json.loads(record_bytes(plan))
    data['points'] = []
    with pytest.raises(ValueError):
        decode_research_record(json.dumps(data).encode(),FT1FamilyPlan)


def test_scalar_envelope_overflow_is_work_refusal_not_chemistry():
    problem = problem_for()
    metrics = tuple(replace(m,target=1e308) if m.kind == 'bond' else m for m in problem.metrics)
    problem = geometric_intrinsic_problem(problem.block,metrics)
    plan = compile_ft1_plan(problem)
    assert plan.trees[0].status == 'work-refused' and not plan.trees[0].faces
    audit_ft1_plan(problem,plan)


@pytest.mark.parametrize('mutation',['radius','theta','total','lower-bracket','face','plan','duplicate'])
def test_provided_scalar_record_binding_tampering(mutation):
    problem = problem_for()
    plan = compile_ft1_plan(problem)
    face = plan.trees[0].faces[0]
    lower = supplied_evaluation(face.lower_radius_bound,face.lengths)
    upper = supplied_evaluation(face.upper_radius_bound,face.lengths)
    trace = FT1RadiusTrace(face.index,lower,upper,())
    with pytest.raises(ValueError):
        if mutation == 'radius':
            audit_radius_evaluation(face,replace(lower,radius=lower.radius+.1))
        elif mutation == 'theta':
            audit_radius_evaluation(face,replace(lower,theta=(lower.theta[0]+.01,*lower.theta[1:])))
        elif mutation == 'total':
            audit_radius_evaluation(face,replace(lower,total=lower.total+.01))
        elif mutation == 'lower-bracket':
            audit_radius_trace(face,replace(trace,lower=upper))
        elif mutation == 'face':
            audit_radius_trace(face,replace(trace,face=face.index+1))
        elif mutation == 'plan':
            audit_ft1_records(problem,plan,FT1AuditRecords('0'*64,0,1,(trace,)))
        else:
            FT1AuditRecords(plan.digest,0,1,(trace,trace))
