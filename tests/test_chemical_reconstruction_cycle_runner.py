"""Private orchestration controls; no tracked-source numerical cohort execution."""
from __future__ import annotations

import hashlib

import pytest
from scripts import chemical_reconstruction_cycle_runner as runner

from dvbfixer.chemical_reconstruction import cycle_solver
from dvbfixer.chemical_reconstruction.cycle_solver import CycleExecutionAborted, solve_cycle_plan
from dvbfixer.chemical_reconstruction.cycle_solver_audit import measure_cycle_construction
from dvbfixer.chemical_reconstruction.template_comparison import SeededHeavyBaseline
from tests.test_chemical_reconstruction_cycle_audit import source_fixture
from tests.test_chemical_reconstruction_cycle_solver import case, mock_witness_solver


@pytest.fixture
def sandbox(tmp_path, monkeypatch):
    problem, prepared, _, witness = source_fixture()
    source = runner.CellSource(prepared, prepared, problem.source, problem.anchors, problem.extra_constraints, {})
    row = {'id': 'synthetic', 'path': 'source.pdb', 'sha256': hashlib.sha256(prepared).hexdigest()}
    profile = {'parent': 'PRO', 'state': 'internal', 'masks': [['CD']]}
    cohort = {'sources': [row], 'profiles': [profile], 'declared_cells': 1, 'source_systems': 1}
    (tmp_path/'source.pdb').write_bytes(prepared)
    monkeypatch.setattr(runner, 'ROOT', tmp_path)
    monkeypatch.setattr(runner, 'check_pins', lambda: (cohort, {}))
    monkeypatch.setattr(runner, 'code_pins', lambda: {'synthetic': '1'*64})
    monkeypatch.setattr(runner, 'runtime', lambda: {'synthetic': True})
    monkeypatch.setattr(runner, 'prepare_cell', lambda *args: source)
    def unavailable(request, masked):
        return SeededHeavyBaseline(request.digest, hashlib.sha256(masked).hexdigest(), 'unavailable', 'synthetic dependency absence')
    monkeypatch.setattr(runner, 'seeded_heavy_baseline', unavailable)
    report = tmp_path/'passing.xml'
    report.write_text('<testsuites><testsuite tests="1" failures="0" errors="0" skipped="0"/></testsuites>')
    preflight = tmp_path/'preflight.json'
    runner.make_preflight(preflight, [report])
    return tmp_path, source, cohort, preflight, witness


def test_frozen_denominator_includes_absent_TRP_without_coordinate_execution():
    cohort = runner.read(runner.LEDGER)
    cells = runner.cells(cohort)
    assert len(cells) == 30
    assert sum(p['parent'] == 'PRO' for _, p, _, _ in cells) == 21
    absent = [(r, p, m, n) for r, p, m, n in cells if r['id'] == '1CRN' and p['parent'] == 'TRP']
    assert len(absent) == 1 and absent[0][0]['targets']['TRP'] is None


@pytest.mark.parametrize('when', ['initial', 'optimizer', 'sink'])
def test_interrupt_retains_auditable_partial_without_fabricating_objective(when, monkeypatch):
    plan, prepared, _ = case()
    def interrupt(*args, **kwargs):
        raise KeyboardInterrupt('synthetic interrupt')
    if when == 'initial':
        monkeypatch.setattr(cycle_solver, 'residual_values', interrupt)
    else:
        def solve(function, count):
            function(tuple(0. for _ in range(count)))
            if when == 'optimizer':
                interrupt()
            return cycle_solver.CycleSolution(tuple(0. for _ in range(count)),
                cycle_solver.CycleSolverStats(True, 1, 'synthetic', 1, 1))
        monkeypatch.setattr(cycle_solver, '_solve', solve)
    with pytest.raises((CycleExecutionAborted, KeyboardInterrupt)) as error:
        solve_cycle_plan(plan, on_branch=interrupt if when == 'sink' else None)
    # Sink interruptions must also carry the already completed prefix.
    assert isinstance(error.value, CycleExecutionAborted)
    result = error.value.partial
    assert len(result.branches) == 1
    assert measure_cycle_construction(plan, prepared, result).status == 'aborted'
    if when == 'initial':
        assert result.branches[0].initial_residuals is None
        assert result.branches[0].last_finite_x is None


def test_stale_preflight_rejected_before_output_reservation(sandbox, monkeypatch):
    root, _, _, preflight, _ = sandbox
    monkeypatch.setattr(runner, 'code_pins', lambda: {'synthetic': '2'*64})
    output = root/'never-reserved'
    with pytest.raises(ValueError, match='stale'):
        runner.run_controls(output, preflight)
    assert not output.exists()


def test_preflight_rejects_failed_or_empty_tests(sandbox):
    root, _, _, _, _ = sandbox
    report = root/'failed.xml'
    report.write_text('<testsuite tests="1" failures="1"/>')
    with pytest.raises(ValueError, match='passing JUnit'):
        runner.make_preflight(root/'invalid.json', [report])
    assert not (root/'invalid.json').exists()


def test_abort_keeps_declared_cells_and_no_completion_or_native_scores(sandbox, monkeypatch):
    root, _, _, preflight, _ = sandbox
    def interrupt(*args):
        raise KeyboardInterrupt('synthetic runner interruption')
    monkeypatch.setattr(runner, '_r1', interrupt)
    output = root/'interrupted'
    with pytest.raises(KeyboardInterrupt):
        runner.run_controls(output, preflight)
    retained = runner.read(output/'interrupted-run.json')
    assert len(retained['controls']) == 1 and retained['controls'][0]['status'] == 'interrupted'
    assert not (output/'complete.json').exists()
    assert not list(output.rglob('reference.json'))
    with pytest.raises(ValueError, match='manifest required'):
        runner.readback_controls(output)
    with pytest.raises(FileExistsError):
        runner.run_controls(output, preflight)


def test_all_arms_return_before_reference_and_saved_readback_never_constructs(sandbox, monkeypatch):
    root, source, _, preflight, witness = sandbox
    plan, _, _ = case()
    mock_witness_solver(plan, witness, monkeypatch)
    called = []
    for name in ('_r1', '_original', '_template'):
        function = getattr(runner, name)
        def track(*args, name=name, function=function):
            result = function(*args)
            called.append(name)
            return result
        monkeypatch.setattr(runner, name, track)
    extract = runner.extract_reference
    def reference(source):
        assert called == ['_r1', '_original', '_template']
        return extract(source)
    monkeypatch.setattr(runner, 'extract_reference', reference)
    output = root/'complete'
    result = runner.run_controls(output, preflight)
    assert result['controls'][0]['status'] == 'measured'
    assert result['controls'][0]['arms']['seeded-PDBFixer']['status'] == 'unavailable'
    def forbidden(*args, **kwargs):
        pytest.fail('readback invoked a coordinate constructor')
    for name in ('initialize_cycle_problem', 'solve_cycle_plan', 'propose', 'seeded_heavy_baseline'):
        monkeypatch.setattr(runner, name, forbidden)
    monkeypatch.setattr(cycle_solver, '_solve', forbidden)
    assert runner.readback_controls(output) == result
    paired = runner.summarize_controls(output)
    assert paired['paired']['raw-vs-seeded-PDBFixer']['excluded_ids'] == [result['controls'][0]['id']]
    # Tamper without updating completion hashes: a file is not trusted because it parses.
    (output/'summary.json').write_text('{}')
    with pytest.raises(ValueError, match='member/hash'):
        runner.readback_controls(output)


def test_source_refusal_preserves_denominator_and_never_calls_arms(sandbox, monkeypatch):
    root, _, _, preflight, _ = sandbox
    def absent(*args):
        raise runner.CellAbsent('synthetic absent target')
    monkeypatch.setattr(runner, 'prepare_cell', absent)
    def forbidden(*args):
        pytest.fail('absent source invoked constructor')
    monkeypatch.setattr(runner, '_r1', forbidden)
    output = root/'absent'
    result = runner.run_controls(output, preflight)
    assert result['controls'][0]['status'] == 'absent'
    assert runner.readback_controls(output) == result


def test_completion_rejects_extra_files_symlinks_and_overwrite(sandbox):
    root, _, _, _, _ = sandbox
    output = root/'reserved'
    output.mkdir()
    runner._commit(output, {'test': True})
    with pytest.raises(FileExistsError):
        runner._commit(output, {'test': False})
    assert runner.read(output/'complete.json') == {'test': True}
    (output/'link').symlink_to(root/'source.pdb')
    with pytest.raises(ValueError, match='symlinks'):
        runner._members(output)


@pytest.mark.parametrize('parent', ['PRO', 'PHE', 'TYR', 'TRP'])
def test_real_source_adapter_metadata_only_exact_frozen_mask(parent, monkeypatch):
    cohort, catalog = runner.check_pins()
    row = cohort['sources'][0]
    profile = next(p for p in cohort['profiles'] if p['parent'] == parent)
    mask = profile['masks'][0]
    def forbidden(*args, **kwargs):
        pytest.fail('source preparation attempted coordinate construction/native scoring')
    for name in ('initialize_cycle_problem', 'solve_cycle_plan', 'propose', 'seeded_heavy_baseline', 'extract_reference'):
        monkeypatch.setattr(runner, name, forbidden)
    source = runner.prepare_cell(row, profile, mask, catalog)
    assert {a.name for a in source.request.ownership.generated} == set(mask)
    assert source.original == runner.source_bytes(row)
    masked, _ = runner.masked_probe_source(source.prepared, source.request)
    assert masked != source.prepared
    if parent == 'PRO':
        assert 'incoming_type_port' in source.evidence['authority']
    else:
        assert not source.extra


def test_real_absent_target_metadata_refusal_does_not_pick_another_chain():
    cohort, catalog = runner.check_pins()
    row = next(r for r in cohort['sources'] if r['id'] == '1CRN')
    profile = next(p for p in cohort['profiles'] if p['parent'] == 'TRP')
    with pytest.raises(runner.CellAbsent, match='enrolled-target-absent:TRP'):
        runner.prepare_cell(row, profile, profile['masks'][0], catalog)


@pytest.mark.parametrize('failure', ['r1-refused', 'template-refused', 'original-unavailable'])
def test_declared_one_arm_failure_does_not_suppress_other_arms_or_delayed_reference(sandbox, monkeypatch, failure):
    root, _, _, preflight, _ = sandbox
    called = []
    failed = {'r1-refused': '_r1', 'template-refused': '_template', 'original-unavailable': '_original'}[failure]
    for name in ('_r1', '_original', '_template'):
        def arm(source, directory, name=name):
            called.append(name)
            if name == failed and failure == 'original-unavailable':
                raise ModuleNotFoundError('synthetic scipy absence', name='scipy')
            return {'status': 'refused', 'reason': 'synthetic orchestration control'}
        monkeypatch.setattr(runner, name, arm)
    original = runner.extract_reference
    def reference(source):
        assert called == ['_r1', '_original', '_template']
        return original(source)
    monkeypatch.setattr(runner, 'extract_reference', reference)
    output = root/'independent'
    result = runner.run_controls(output, preflight)
    assert result['controls'][0]['status'] == 'measured'


def test_unexpected_programming_failure_aborts_not_unavailable(sandbox, monkeypatch):
    root, _, _, preflight, _ = sandbox
    def fail(*args):
        raise ModuleNotFoundError('unexpected', name='not_a_declared_dependency')
    monkeypatch.setattr(runner, '_r1', fail)
    with pytest.raises(ModuleNotFoundError):
        runner.run_controls(root/'bug', preflight)
    assert runner.read(root/'bug/interrupted-run.json')['status'] == 'aborted'
    assert not (root/'bug/complete.json').exists()
