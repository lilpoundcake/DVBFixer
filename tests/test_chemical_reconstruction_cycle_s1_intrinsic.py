"""Synthetic scalar UNIT controls only; no source/native cohort or pose placement."""
from __future__ import annotations

import json
from dataclasses import replace
from itertools import combinations
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from dvbfixer.chemical_reconstruction import cycle_s1_intrinsic as engine
from dvbfixer.chemical_reconstruction import cycle_s1_intrinsic_geometry as geometry
from dvbfixer.chemical_reconstruction.cycle_s1_intrinsic import (
    IntrinsicExecutionAborted,
    IntrinsicTracker,
    read_intrinsic,
    run_intrinsic,
)
from dvbfixer.chemical_reconstruction.cycle_s1_intrinsic_audit import (
    audit_intrinsic_points,
    audit_intrinsic_result,
    audit_intrinsic_seed,
)
from dvbfixer.chemical_reconstruction.cycle_s1_intrinsic_contract import (
    IntrinsicMetric,
    IntrinsicNumericalError,
    IntrinsicResult,
    geometric_intrinsic_problem,
    source_intrinsic_problem,
)
from dvbfixer.chemical_reconstruction.cycle_solve_plan import record_bytes
from dvbfixer.chemical_reconstruction.cycle_topology_graph import GraphBlock
from dvbfixer.chemical_reconstruction.research_decode import decode_research_record

LEDGER = Path(__file__).parents[1]/'docs/plans/chemical-reconstruction-topology-s1-controls-v1.json'
ROWS = json.loads(LEDGER.read_bytes())['intrinsic_scalar_controls']


def scalar_problem(row=ROWS[0]):
    block = GraphBlock(tuple(row['nodes']),tuple(tuple(e) for e in row['edges']))
    overrides = {tuple(r['atoms']): r['target_angstrom'] for r in row['edge_overrides']}
    metrics = [IntrinsicMetric('bond',e,float(overrides.get(e,row['default_edge_target_angstrom']))) for e in block.edges]
    angles = {(min(r['atoms'][0],r['atoms'][2]),r['atoms'][1],max(r['atoms'][0],r['atoms'][2])):r['degree'] for r in row['angle_overrides']}
    for c in block.nodes:
        near = sorted(b if a == c else a for a,b in block.edges if c in {a,b})
        for a,b in combinations(near,2):
            default = row['degree_two_angle_degree']
            target = angles[(a,c,b)] if len(near) > 2 else default[str(c)] if isinstance(default,dict) else default
            metrics.append(IntrinsicMetric('angle',(a,c,b),float(target)))
    return geometric_intrinsic_problem(block,tuple(metrics))


@pytest.mark.parametrize('row',ROWS,ids=[r['id'] for r in ROWS])
def test_frozen_scalar_inputs_unit_mechanism_not_scientific_run(row,tmp_path):
    problem = scalar_problem(row)
    result = run_intrinsic(problem,tmp_path/'unit-evidence')
    assert len(result.branches) == 2*len(problem.embeddings)
    assert not result.geometry_approved and not result.H_parent_approved and not result.production_enabled and not result.md_ready
    assert result.problem.origin_kind == 'synthetic-geometric-scalars' and not result.problem.identities
    for branch in result.branches:
        assert branch.solver_calls <= 1 and branch.objective_calls+branch.inequality_calls <= 100001
        if branch.status == 'unsupported-face':
            assert branch.seed is None and branch.solver_calls == 0
        if branch.status == 'coordinates-returned':
            assert branch.external_audits == 3 and branch.raw_audit is not None and branch.rounded_audit is not None
            assert geometry.vector_counts(problem,branch.candidate)[1] == len(branch.final_inequalities)
    if row['id'] == 'inconsistent-triangle':
        assert not any(b.intrinsic_passed for b in result.branches)
    # Feasible design is NOT a mandatory optimizer pass rate. Failures remain in
    # complete branch evidence with no post-hoc seed/profile amendment.
    audit_intrinsic_result(problem,result)
    restored = read_intrinsic(problem,tmp_path/'unit-evidence')
    assert record_bytes(restored) == record_bytes(result)


def test_regular_scaffold_gauge_and_variable_length_not_fixed():
    problem = scalar_problem()
    seed = geometry.make_intrinsic_seed(problem,0,1)
    assert len(geometry.variable_order(problem,0)) == 9
    assert len(seed.points) == 6 and seed.linear_residual == 0.
    audit_intrinsic_seed(problem,0,1,seed)
    assert audit_intrinsic_points(problem,0,1,seed.points).passed
    outer = problem.embeddings[0].faces[problem.embeddings[0].outer_face]
    assert (outer[1],0) in geometry.variable_order(problem,0)
    assert geometry.unpack(problem,0,geometry.pack(problem,0,seed.points)) == seed.points


def k4_problem():
    # Additional scalar-only direct-solve UNIT probe, not a new chemical cohort.
    block = GraphBlock((0,1,2,3),tuple(combinations(range(4),2)))
    metrics = [IntrinsicMetric('bond',e,1.4) for e in block.edges]
    metrics += [IntrinsicMetric('angle',(a,c,b),60.) for c in block.nodes
                for a,b in combinations([i for i in block.nodes if i != c],2)]
    return geometric_intrinsic_problem(block,tuple(metrics))


def test_direct_solve_equations_and_saved_readback_without_direct_solve(monkeypatch):
    problem = k4_problem()
    seed = geometry.make_intrinsic_seed(problem,0,1)
    assert len(seed.interior) == 1 and seed.linear_residual <= 1e-10
    monkeypatch.setattr(np.linalg,'solve',lambda *a,**k: pytest.fail('readback called direct solve'))
    audit_intrinsic_seed(problem,0,1,seed)
    with pytest.raises(ValueError):
        audit_intrinsic_seed(problem,0,1,replace(seed,interior=((20.,20.),)))


def test_singular_direct_solve_is_retained_no_retry(monkeypatch,tmp_path):
    calls = []
    def singular(*args,**kwargs):
        calls.append(1)
        raise np.linalg.LinAlgError('unit-singular')
    monkeypatch.setattr(np.linalg,'solve',singular)
    result = run_intrinsic(k4_problem(),tmp_path/'singular')
    assert len(calls) == sum(e.bounded_faces_edge_fused for e in result.problem.embeddings)*2
    assert all(b.status in {'unsupported-face','seed-refused'} and b.solver_calls == 0 for b in result.branches)
    assert all(b.seed is None or b.seed.boundary for b in result.branches)
    audit_intrinsic_result(result.problem,result)


def test_frozen_slsqp_arguments_and_single_call_per_start(monkeypatch,tmp_path):
    from scipy import optimize
    calls = []
    def injected(fun,x,**kwargs):
        calls.append(kwargs)
        assert np.isfinite(fun(x))
        assert np.isfinite(kwargs['constraints'][0]['fun'](x)).all()
        return SimpleNamespace(x=x,success=True,status=0,message='unit injected result',nfev=1,njev=0,nit=0)
    monkeypatch.setattr(optimize,'minimize',injected)
    result = run_intrinsic(scalar_problem(),tmp_path/'args')
    assert len(calls) == 2
    for kw in calls:
        assert kw['method'] == 'SLSQP' and kw['jac'] == '2-point'
        assert kw['options'] == dict(maxiter=600,ftol=1e-10,finite_diff_rel_step=1e-6,disp=False,workers=1)
        assert set(kw['constraints'][0]) == {'type','fun'} and kw['constraints'][0]['type'] == 'ineq'
    assert all(b.objective_calls == b.inequality_calls == 1 for b in result.branches)


def test_blocked_100001st_callback_counted_not_evaluated_and_invalid_counted(monkeypatch):
    problem = scalar_problem()
    seed = geometry.make_intrinsic_seed(problem,0,1)
    x = geometry.pack(problem,0,seed.points)
    tracker = IntrinsicTracker(problem,0,1)
    tracker.objective_calls = 99999
    tracker.objective(x)
    last = tracker.last_x,tracker.last_values
    monkeypatch.setattr(engine,'numerical_vectors',lambda *a: pytest.fail('blocked call evaluated'))
    with pytest.raises(IntrinsicNumericalError,match='blocked-100001'):
        tracker.inequality(x)
    assert tracker.objective_calls+tracker.inequality_calls == 100001 and (tracker.last_x,tracker.last_values) == last
    tracker = IntrinsicTracker(problem,0,1)
    with pytest.raises(IntrinsicNumericalError):
        tracker.objective((float('nan'),)*len(x))
    assert tracker.objective_calls == 1 and tracker.last_x is None


@pytest.mark.parametrize('sizes',[(65537,1),(1,65537),(True,1),(-1,1)])
def test_vector_guard_boundary_without_fabricated_large_graph(sizes):
    geometry.check_vector_sizes(65536,65536)
    with pytest.raises(IntrinsicNumericalError):
        geometry.check_vector_sizes(*sizes)


def test_missing_runtime_prevents_scaffolds(monkeypatch,tmp_path):
    monkeypatch.setattr(engine,'intrinsic_environment',lambda: ((('unit','missing-scipy'),),'dependency-unavailable:unit'))
    monkeypatch.setattr(engine,'make_intrinsic_seed',lambda *a: pytest.fail('unavailable runtime created coordinates'))
    result = run_intrinsic(scalar_problem(),tmp_path/'unavailable')
    assert all(b.status == 'unavailable' and b.seed is None and b.solver_calls == 0 for b in result.branches)


@pytest.mark.parametrize('error',[RuntimeError,KeyboardInterrupt])
def test_abort_retains_last_finite_and_prefix_and_never_publishes_completion(monkeypatch,tmp_path,error):
    from scipy import optimize
    def interrupted(fun,x,**kwargs):
        fun(x)
        raise error('unit-interrupt-after-finite')
    monkeypatch.setattr(optimize,'minimize',interrupted)
    path = tmp_path/'aborted'
    with pytest.raises(IntrinsicExecutionAborted) as caught:
        run_intrinsic(scalar_problem(),path)
    partial = caught.value.partial
    assert len(partial.branches) == 1 and partial.branches[0].status == 'aborted'
    assert partial.branches[0].last_x is not None and partial.branches[0].solver_calls == 1
    assert (path/'aborted.json').is_file() and not (path/'manifest.json').exists()
    assert decode_research_record((path/'aborted.json').read_bytes(),IntrinsicResult) == partial
    with pytest.raises(FileExistsError):
        run_intrinsic(scalar_problem(),path)


def test_readback_disables_constructors_direct_solve_optimizer_and_geometry_acceptance_is_separate(monkeypatch,tmp_path):
    from scipy import optimize
    problem = scalar_problem()
    result = run_intrinsic(problem,tmp_path/'saved')
    def forbidden(*args,**kwargs):
        pytest.fail('readback invoked constructor/solve/optimizer')
    for obj,name in ((geometry,'make_intrinsic_seed'),(engine,'make_intrinsic_seed'),(engine,'run_intrinsic'),
                     (np.linalg,'solve'),(optimize,'minimize')):
        monkeypatch.setattr(obj,name,forbidden)
    audit_intrinsic_result(problem,result)
    assert read_intrinsic(problem,tmp_path/'saved') == result


@pytest.mark.parametrize('mutation',['round','raw','objective','inequality','seed','label','success'])
def test_semantic_trace_tampering_is_rejected(mutation,tmp_path):
    problem = scalar_problem()
    result = run_intrinsic(problem,tmp_path/'saved')
    b = result.branches[0]
    with pytest.raises(ValueError):
        if mutation == 'round':
            b = replace(b,rounded=((99.,99.),*b.rounded[1:]))
        elif mutation == 'raw':
            b = replace(b,raw=((99.,99.),*b.raw[1:]))
        elif mutation == 'objective':
            b = replace(b,raw_audit=replace(b.raw_audit,objective=42.))
        elif mutation == 'inequality':
            b = replace(b,final_inequalities=(42.,*b.final_inequalities[1:]))
        elif mutation == 'seed':
            b = replace(b,seed=replace(b.seed,boundary=((99.,99.),*b.seed.boundary[1:])))
        elif mutation == 'label':
            b = replace(b,orientation=-1)
        else:
            b = replace(b,success=not b.success)
        audit_intrinsic_result(problem,replace(result,branches=(b,*result.branches[1:])))


def test_synthetic_type_cannot_be_passed_as_chemical_source_and_input_rejects_ideal_fields():
    problem = scalar_problem()
    with pytest.raises(ValueError):
        source_intrinsic_problem(problem)
    data = json.loads(record_bytes(IntrinsicResult(problem,(),(),aborted_reason='unit empty prefix')))
    data['problem']['ideal_position'] = []
    with pytest.raises(ValueError):
        decode_research_record(json.dumps(data).encode(),IntrinsicResult)


@pytest.mark.parametrize('name',['PHE','TYR','TRP'])
def test_source_adapter_is_scalar_only_and_keeps_metadata_counts_without_initializing(name,monkeypatch):
    from tests.test_chemical_reconstruction_cycle_s1 import source_plan
    _,_,admission = source_plan(name)
    monkeypatch.setattr(geometry,'make_intrinsic_seed',lambda *a: pytest.fail('source adapter generated starts'))
    problem = source_intrinsic_problem(admission.intrinsic)
    assert problem.origin_kind == 'source-bound-scalars'
    assert not hasattr(problem,'observations') and not hasattr(problem,'source') and not hasattr(problem,'positions')
    for label in admission.labels:
        assert geometry.vector_counts(problem,label.candidate_index) == (label.intrinsic_residual_count,label.intrinsic_inequality_count)


def test_false_optimizer_success_cannot_approve_bad_raw_geometry(monkeypatch,tmp_path):
    from scipy import optimize
    def bad_result(fun,x,**kwargs):
        # Intentional numerical UNIT fault, not an alternative initializer.
        x = x.copy()
        x[-1] += 2.
        fun(x)
        return SimpleNamespace(x=x,success=True,status=0,message='unit bad geometry',nfev=1,njev=0,nit=0)
    monkeypatch.setattr(optimize,'minimize',bad_result)
    result = run_intrinsic(scalar_problem(),tmp_path/'bad-return')
    assert all(b.success and not b.intrinsic_passed and b.raw_audit.findings for b in result.branches)
    audit_intrinsic_result(result.problem,result)


def test_declared_nonfinite_callback_is_failure_not_retry(monkeypatch,tmp_path):
    from scipy import optimize
    calls = []
    def invalid(fun,x,**kwargs):
        calls.append(1)
        fun(np.full_like(x,np.nan))
        pytest.fail('nonfinite callback was accepted')
    monkeypatch.setattr(optimize,'minimize',invalid)
    result = run_intrinsic(scalar_problem(),tmp_path/'nonfinite')
    assert len(calls) == 2
    assert all(b.status == 'numerical-failed' and b.objective_calls == 1 and b.last_x is None for b in result.branches)


def test_no_completion_index_or_changed_member_is_not_a_readable_run(tmp_path):
    problem = scalar_problem()
    path = tmp_path/'hashes'
    run_intrinsic(problem,path)
    (path/'branch-00.json').write_bytes(b'{}')
    with pytest.raises(ValueError,match='completion-hash'):
        read_intrinsic(problem,path)
    (path/'manifest.json').unlink()
    with pytest.raises(ValueError):
        read_intrinsic(problem,path)


def test_effective_workers_option_missing_fails_before_coordinates(monkeypatch,tmp_path):
    from scipy.optimize import _slsqp_py
    monkeypatch.setattr(_slsqp_py,'_minimize_slsqp',lambda f,x: None)
    monkeypatch.setattr(engine,'make_intrinsic_seed',lambda *a: pytest.fail('unsupported options generated coordinates'))
    result = run_intrinsic(scalar_problem(),tmp_path/'unsupported-runtime')
    assert all(b.status == 'unavailable' and 'unsupported-effective' in b.reason and b.seed is None for b in result.branches)


def test_seed_domain_refusal_is_not_clipped_or_retried(monkeypatch,tmp_path):
    problem = scalar_problem()
    problem = geometric_intrinsic_problem(problem.block,(replace(problem.metrics[0],target=2.),*problem.metrics[1:]))
    from scipy import optimize
    monkeypatch.setattr(optimize,'minimize',lambda *a,**k: pytest.fail('refused scaffold was optimized'))
    result = run_intrinsic(problem,tmp_path/'seed-domain')
    assert all(b.status == 'seed-refused' and 'intrinsic-bounds' in b.reason and b.solver_calls == 0 for b in result.branches)
    audit_intrinsic_result(problem,result)


def test_independent_measurement_does_not_call_optimizer_vectors(monkeypatch):
    problem = scalar_problem()
    seed = geometry.make_intrinsic_seed(problem,0,1)
    monkeypatch.setattr(geometry,'numerical_vectors',lambda *a: pytest.fail('independent acceptance used optimizer vectors'))
    assert audit_intrinsic_points(problem,0,1,seed.points).passed
