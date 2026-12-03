"""Frozen private 30-cell R1/original/PDBFixer comparison and constructor-free readback.

No public structure output, H, projection, retry/resume or scientific qualification.
--preflight seals current code/environment and passing JUnit evidence. --run requires
that exact snapshot before reserving a new project-owned output directory.
"""
from __future__ import annotations

import argparse
import contextlib
import hashlib
import json
import os
import signal
import statistics
import tempfile
import xml.etree.ElementTree as ET
from dataclasses import asdict, dataclass, replace
from pathlib import Path

from scripts.chemical_reconstruction_all20_controls import HEAVY_POLICY, authority_for
from scripts.chemical_reconstruction_ccd_controls import ROOT, _json
from scripts.chemical_reconstruction_cycle_contract_controls import check_pins as check_r0_pins
from scripts.chemical_reconstruction_cycle_contract_controls import prepare_cell as prepare_r0_pro
from scripts.chemical_reconstruction_fixed_distal_controls import prepare_fixed_pro_port

from dvbfixer.chemical_reconstruction.candidate_audit import audit_candidate
from dvbfixer.chemical_reconstruction.comparison_metrics import measure_common_heavy
from dvbfixer.chemical_reconstruction.construction import proposal_admission, propose
from dvbfixer.chemical_reconstruction.contracts import ContractError, Observation, Unit
from dvbfixer.chemical_reconstruction.cycle_audit import measure_cycle_geometry
from dvbfixer.chemical_reconstruction.cycle_contract import (
    CycleConstructionProblem,
    compile_cycle_problem,
    constraint_request,
)
from dvbfixer.chemical_reconstruction.cycle_initialization import (
    CycleInitializerRecord,
    audit_cycle_initializer,
    initialize_cycle_problem,
)
from dvbfixer.chemical_reconstruction.cycle_solve_plan import (
    CycleSolvePlan,
    CycleSolvePlanError,
    compile_cycle_solve_plan,
    record_bytes,
)
from dvbfixer.chemical_reconstruction.cycle_solver import (
    CycleConstructionResult,
    CycleExecutionAborted,
    cycle_environment,
    solve_cycle_plan,
)
from dvbfixer.chemical_reconstruction.cycle_solver_audit import (
    CycleConstructionAudit,
    audit_cycle_construction,
    measure_cycle_construction,
)
from dvbfixer.chemical_reconstruction.cycle_source import CycleSourceMetadata, bind_cycle_source
from dvbfixer.chemical_reconstruction.observed_peptide import (
    _parse_source,
    compile_peptide_request_plan,
    select_interior_target,
)
from dvbfixer.chemical_reconstruction.plan_compiler import PlanCompilationError
from dvbfixer.chemical_reconstruction.proposals import GeometryPlan, ProposalResult
from dvbfixer.chemical_reconstruction.research_decode import (
    MAX_BYTES,
    decode_research_record,
    parse_research_json,
)
from dvbfixer.chemical_reconstruction.source_preparation import (
    audit_source_transport,
    prepare_source,
    prepare_source_probe,
)
from dvbfixer.chemical_reconstruction.template_comparison import (
    SeededHeavyBaseline,
    audit_seeded_baseline,
    masked_probe_source,
    seeded_heavy_baseline,
    template_environment,
)
from dvbfixer.domain.structure_identity import ExactAtomRef
from dvbfixer.ffutils.geometry import ChiralityError
from dvbfixer.pdb_component_reconstruction import _component_ref

PROTOCOL = ROOT/'docs/plans/chemical-reconstruction-cycle-solver-v1.md'
LEDGER = ROOT/'docs/plans/chemical-reconstruction-cycle-solver-cohort-v1.json'
PROTOCOL_SHA256 = '88cb776bdf3bb35053d9e463307d8d36ca8b765bab8b18e8d1350bd87ff3bd7b'
LEDGER_SHA256 = 'f6c097f6c14d1394b2fc0b9c64984fd7a35eb488b7e207d73137b8407f695075'
ADMISSION_AMENDMENT = ROOT/'docs/plans/chemical-reconstruction-fixed-distal-amendment-v1.md'
ADMISSION_AMENDMENT_SHA256 = '452f8eb35d2dc32546c5b1b03be41379cdb992b8896c48dad677138bb7dbc073'
ARMS = ('r1', 'original', 'seeded-PDBFixer')


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024*1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def canonical(value):
    return json.dumps(_json(value), sort_keys=True, separators=(',', ':'), ensure_ascii=False, allow_nan=False)


def same(actual, expected, code):
    if canonical(actual) != canonical(expected):
        raise ValueError(code)


def owned(path):
    path = Path(path).resolve()
    if not path.is_relative_to(ROOT.resolve()):
        raise ValueError('research evidence must remain inside the project')
    return path


def write_bytes(path, data):
    with Path(path).open('xb') as handle:
        handle.write(data)
        handle.flush()
        os.fsync(handle.fileno())
    _sync_directory(Path(path).parent)


def _sync_directory(path):
    fd = os.open(path, os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def write(path, value):
    data = canonical(value).encode('utf-8')
    parse_research_json(data)
    write_bytes(path, data)


def read(path):
    with Path(path).open('rb') as handle:
        return parse_research_json(handle.read(MAX_BYTES+1))


def dto(path, cls):
    with Path(path).open('rb') as handle:
        return decode_research_record(handle.read(MAX_BYTES+1), cls)


def cells(cohort):
    result = []
    for row in cohort['sources']:
        for profile in cohort['profiles']:
            for mask in profile['masks']:
                result.append((row, profile, mask, row['id']+'-'+profile['parent']+'-'+'-'.join(mask)))
    if len(result) != cohort['declared_cells'] or len({c[3] for c in result}) != len(result):
        raise ValueError('cohort denominator/unique identity mismatch')
    return result


def source_bytes(row):
    data = (ROOT/row['path']).read_bytes()
    if hashlib.sha256(data).hexdigest() != row['sha256']:
        raise ValueError('frozen source hash mismatch')
    return data


def check_pins():
    _, catalog = check_r0_pins()
    for path, pin in ((PROTOCOL, PROTOCOL_SHA256), (LEDGER, LEDGER_SHA256),
                      (ADMISSION_AMENDMENT, ADMISSION_AMENDMENT_SHA256)):
        if sha(path) != pin:
            raise ValueError('frozen R1 protocol/ledger mismatch')
    cohort = read(LEDGER)
    for path, pin in cohort['authority_pins'].items():
        if sha(ROOT/path) != pin:
            raise ValueError('frozen R1 authority mismatch:'+path)
    for row in cohort['sources']:
        source_bytes(row)
    cells(cohort)
    return cohort, catalog


def code_pins():
    paths = set((ROOT/'src/dvbfixer').rglob('*.py'))
    paths.update((ROOT/'scripts').glob('chemical_reconstruction_*.py'))
    paths.update((ROOT/'tests').glob('test_chemical_reconstruction*.py'))
    paths.add(Path(__file__).resolve())
    return {str(p.relative_to(ROOT)): sha(p) for p in sorted(paths)}


def runtime():
    import dvbfixer
    from dvbfixer.profile_readiness import pdbfixer_resources_ready
    if Path(dvbfixer.__file__).resolve().parent != (ROOT/'src/dvbfixer').resolve():
        raise ValueError('research runner must import this checkout, not another installed source')
    try:
        template = {'status': 'available' if pdbfixer_resources_ready() else 'unavailable', 'versions': template_environment()}
    except (ModuleNotFoundError, FileNotFoundError) as exc:
        template = {'status': 'unavailable', 'reason': str(exc)}
    return {'dvbfixer': dvbfixer.__version__, 'numerical': cycle_environment(), 'template': template}


def test_report(path):
    path = owned(path)
    root = ET.parse(path).getroot()
    suites = [root] if root.tag == 'testsuite' else list(root.findall('testsuite'))
    total = sum(int(s.get('tests', '0')) for s in suites)
    skipped = sum(int(s.get('skipped', '0')) for s in suites)
    if total <= skipped or any(int(s.get('errors', '0')) or int(s.get('failures', '0')) for s in suites):
        raise ValueError('preflight needs nonempty passing JUnit evidence')
    return {'path': str(path.relative_to(ROOT)), 'sha256': sha(path), 'tests': total, 'skipped': skipped}


def make_preflight(path, reports):
    cohort, _ = check_pins()
    if not reports:
        raise ValueError('passing JUnit evidence required before scientific execution')
    record = {'schema': 'dvbfixer.cycle-cohort-preflight.v1', 'protocol_sha256': PROTOCOL_SHA256,
        'admission_amendment_sha256': ADMISSION_AMENDMENT_SHA256,
        'ledger_sha256': LEDGER_SHA256, 'cells': [c[3] for c in cells(cohort)],
        'code_sha256': code_pins(), 'runtime': runtime(), 'test_reports': [test_report(p) for p in reports],
        'scientific_execution_started': False, 'production_enabled': False}
    path = owned(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    write(path, record)
    return record


def verify_preflight(path):
    record = read(owned(path))
    cohort, catalog = check_pins()
    expected = {'schema': 'dvbfixer.cycle-cohort-preflight.v1', 'protocol_sha256': PROTOCOL_SHA256,
        'admission_amendment_sha256': ADMISSION_AMENDMENT_SHA256,
        'ledger_sha256': LEDGER_SHA256, 'cells': [c[3] for c in cells(cohort)], 'code_sha256': code_pins(),
        'runtime': runtime(), 'test_reports': [test_report(ROOT/p['path']) for p in record['test_reports']],
        'scientific_execution_started': False, 'production_enabled': False}
    if not expected['test_reports']:
        raise ValueError('missing qualification evidence')
    same(record, expected, 'stale or tampered preflight')
    return cohort, catalog, record


class CellAbsent(ContractError):
    pass


@dataclass(frozen=True)
class CellSource:
    original: bytes
    prepared: bytes
    request: object
    anchors: tuple
    extra: tuple
    evidence: dict


def prepare_cell(row, profile, mask, catalog, emit=lambda name, value: None):
    original = source_bytes(row)
    _, atoms = _parse_source(original)
    chain = next(a.chain_id for a in atoms if a.record == 'ATOM  ')
    if chain != row['chain']:
        raise RuntimeError('first-chain enrollment drift')
    parent = profile['parent']
    try:
        identity = select_interior_target(original, parent, chain=chain,
                                          number=row['targets'][parent] if row.get('literal_target') else None)
    except ContractError as exc:
        if row['targets'][parent] is None and str(exc) == row['absent_target_reasons'][parent]:
            raise CellAbsent('enrolled-target-absent:'+parent) from exc
        raise
    expected = dict(model=1, chain_id=chain, sequence_number=row['targets'][parent], insertion_code='', alternate_location='', occurrence=1)
    if asdict(identity) != expected:
        raise RuntimeError('literal target enrollment drift')
    emit('selection', asdict(identity))
    preparation = prepare_source(original)
    emit('preparation', {'digest': preparation.digest, 'prepared_sha256': preparation.prepared_sha256,
                         'removed_metadata': preparation.removed_metadata})
    evidence = {}
    authority = authority_for(parent, profile['state'], identity, evidence)
    emit('authority', evidence)
    probe = prepare_source_probe(preparation, authority, withheld=frozenset(mask))
    expected_mask = frozenset(ExactAtomRef(identity, n) for n in mask)
    if probe.request.ownership.generated != expected_mask:
        raise ContractError('natural incompleteness must not enlarge frozen mask')
    if any(expected_mask & {c.link.component_atom, c.link.other_atom} for c in probe.request.connections):
        raise ContractError('generated-external-link-unqualified')
    emit('probe', probe)
    request = probe.request
    anchors = tuple(ExactAtomRef(identity, n) for n in ('CA', 'N', 'C'))
    extra = ()
    if parent == 'PRO':
        if 'CD' in mask:
            legacy_row = dict(row, residue_number=identity.sequence_number, insertion_code=identity.insertion_code)
            same_request, anchors, extra, proof = prepare_r0_pro(legacy_row, mask, catalog)
            if same_request.digest != request.digest:
                raise RuntimeError('unchanged R0 PRO source adapter drift')
        else:
            extra, proof = prepare_fixed_pro_port(preparation, authority, probe, catalog)
        evidence['incoming_type_port'] = proof
        emit('incoming-type-port', proof)
    effective = constraint_request(request, extra)
    if not audit_source_transport(preparation, replace(probe, request=effective)).passed:
        raise RuntimeError('source byte transport audit failed')
    return CellSource(original, preparation.prepared_text.encode('ascii'), request, anchors, extra,
                      {'authority': evidence, 'probe': probe, 'preparation_digest': preparation.digest})


def source_snapshot(source):
    return {'original_sha256': hashlib.sha256(source.original).hexdigest(),
        'prepared_sha256': hashlib.sha256(source.prepared).hexdigest(), 'request': source.request,
        'anchors': source.anchors, 'extra': source.extra, 'evidence': source.evidence}


def _r1(source, directory):
    try:
        problem = compile_cycle_problem(source.request, source.anchors, extra_constraints=source.extra)
    except ContractError as exc:
        return {'status': 'refused', 'reason': str(exc)}
    write(directory/'problem.json', problem)
    metadata = bind_cycle_source(problem, source.prepared)
    write(directory/'metadata.json', metadata)
    initializer = initialize_cycle_problem(problem)
    write(directory/'initializer.json', initializer)
    if initializer.status != 'initialized-unvalidated':
        return {'status': initializer.status, 'reason': initializer.reason}
    initial = tuple(measure_cycle_geometry(problem, source.prepared, metadata, s.additions, phase='initial') for s in initializer.starts)
    write(directory/'initial.json', initial)
    try:
        plan = compile_cycle_solve_plan(initializer, source.prepared, metadata)
    except CycleSolvePlanError as exc:
        return {'status': 'unavailable' if str(exc).endswith('unavailable') else 'refused', 'reason': str(exc)}
    write(directory/'plan.json', plan)
    def retain(branch):
        write_bytes(directory/f'branch-{branch.index:02d}.json', record_bytes(branch))
    try:
        result = solve_cycle_plan(plan, on_branch=retain)
    except CycleExecutionAborted as exc:
        write(directory/'partial.json', exc.partial)
        for branch in exc.partial.branches:
            path = directory/f'branch-{branch.index:02d}.json'
            if path.exists():
                if path.read_bytes() != record_bytes(branch):
                    raise RuntimeError('durable branch changed during execution') from exc
            else:
                retain(branch)
        raise
    write(directory/'result.json', result)
    report = measure_cycle_construction(plan, source.prepared, result)
    write(directory/'audit.json', report)
    return {'status': report.status, 'reason': 'all-eight-numerical-and-independent-audit-outcomes-retained'}


def _original(source, directory):
    try:
        plan = compile_peptide_request_plan(source.request, HEAVY_POLICY)
    except PlanCompilationError as exc:
        return {'status': 'refused', 'reason': str(exc), 'proposal_called': False}
    write(directory/'plan.json', plan)
    result = propose(source.request, plan)
    write(directory/'result.json', result)
    return {'status': result.status, 'reason': result.reason, 'proposal_called': True}


TEMPLATE_REFUSALS = {'template-source-identity-not-representable-in-OpenMM', 'template-temporary-extra-missing-or-ambiguous-atoms'}


def _template(source, directory):
    masked, removed = masked_probe_source(source.prepared, source.request)
    write_bytes(directory/'masked.pdb', masked)
    write(directory/'removed.json', removed)
    try:
        result = seeded_heavy_baseline(source.request, masked)
    except (ChiralityError, ValueError) as exc:
        if not isinstance(exc, ChiralityError) and str(exc) not in TEMPLATE_REFUSALS:
            raise
        return {'status': 'refused', 'reason': str(exc), 'exception': type(exc).__name__,
                'transport_returned': False}
    write(directory/'result.json', result)
    return {'status': result.status, 'reason': result.reason, 'transport_returned': True}


def extract_reference(source):
    """Called only after all three arm-return events; no fitting/selection."""
    if hashlib.sha256(source.prepared).hexdigest() != source.request.source_sha256:
        raise RuntimeError('reference source byte binding failed')
    lines, atoms = _parse_source(source.prepared)
    wanted = source.request.ownership.generated
    result = tuple(Observation(ExactAtomRef(_component_ref(a), a.name), a.element, a.position, Unit.ANGSTROM,
        float(lines[a.line_index][54:60])) for a in atoms if ExactAtomRef(_component_ref(a), a.name) in wanted)
    if len(result) != len(wanted) or {o.identity for o in result} != wanted:
        raise RuntimeError('incomplete exact native reference')
    return result


def measurements(source, directory, reference):
    request = constraint_request(source.request, source.extra)
    result = {}
    def score(key, additions):
        complete = len(additions) == len(request.ownership.generated) and {o.identity for o in additions} == request.ownership.generated
        result[key] = measure_common_heavy(request, HEAVY_POLICY, additions, reference) if complete else {'status': 'unscored-incomplete-or-no-selection'}
    r1 = dto(directory/'r1/result.json', CycleConstructionResult) if (directory/'r1/result.json').exists() else None
    report = dto(directory/'r1/audit.json', CycleConstructionAudit) if r1 is not None else None
    for index in range(8):
        branch = r1.branches[index] if r1 is not None else None
        for phase in ('raw', 'rounded'):
            score(f'r1-branch-{index:02d}-{phase}', getattr(branch, phase) if branch else ())
    original = dto(directory/'original/result.json', ProposalResult) if (directory/'original/result.json').exists() else None
    template = dto(directory/'seeded-PDBFixer/result.json', SeededHeavyBaseline) if (directory/'seeded-PDBFixer/result.json').exists() else None
    for phase in ('raw', 'rounded'):
        selected = r1.branches[report.selected_index] if report and report.selected_index is not None else None
        score('r1-selected-'+phase, getattr(selected, phase) if selected else ())
        candidate = getattr(original, phase) if original else None
        score('original-'+phase, candidate.additions if candidate else ())
        score('seeded-PDBFixer-'+phase, getattr(template, phase) if template else ())
    result['native-reference-diagnostic-only'] = measure_common_heavy(request, HEAVY_POLICY, reference, reference)
    return result


def _interrupt(exc):
    while exc is not None:
        if isinstance(exc, KeyboardInterrupt):
            return True
        exc = exc.__cause__
    return False


def _run_cell(row, profile, mask, name, output, catalog):
    directory = output/name
    directory.mkdir()
    events = directory/'events'
    events.mkdir()
    journal = []
    def event(stage):
        value = {'index': len(journal), 'stage': stage}
        write(events/f'{len(journal):03d}.json', value)
        journal.append(value)
    item = {'id': name, 'source': row['id'], 'parent': profile['parent'], 'state': profile['state'], 'mask': mask,
            'status': 'in-progress', 'arms': {arm: {'status': 'not-executed'} for arm in ARMS}}
    write_bytes(directory/'original.pdb', source_bytes(row))
    event('source-start')
    def emit(stage, value):
        write(directory/('source-'+stage+'.json'), value)
    try:
        try:
            source = prepare_cell(row, profile, mask, catalog, emit)
        except ContractError as exc:
            item.update(status='absent' if isinstance(exc, CellAbsent) else 'source-refused', reason=str(exc))
            event(item['status'])
            return item
        write_bytes(directory/'prepared.pdb', source.prepared)
        write(directory/'source.json', source_snapshot(source))
        event('source-admitted')
        for arm, function in (('r1', _r1), ('original', _original), ('seeded-PDBFixer', _template)):
            arm_dir = directory/arm
            arm_dir.mkdir()
            event(arm+'-start')
            try:
                state = function(source, arm_dir)
            except ModuleNotFoundError as exc:
                if (exc.name or '').split('.')[0] not in {'numpy', 'scipy', 'openmm', 'pdbfixer', 'Bio', 'gemmi', 'rdkit'}:
                    raise
                state = {'status': 'unavailable', 'reason': str(exc), 'exception': type(exc).__name__}
            write(arm_dir/'status.json', state)
            item['arms'][arm] = state
            event(arm+'-returned')
        event('reference-start')
        reference = extract_reference(source)
        write(directory/'reference.json', reference)
        write(directory/'measurements.json', measurements(source, directory, reference))
        item.update(status='measured', reason='three-independent-arms-completed-before-native-scoring')
        event('measured')
        return item
    except BaseException as exc:
        item.update(status='interrupted' if _interrupt(exc) else 'aborted', reason=type(exc).__name__+':'+str(exc))
        event(item['status'])
        raise
    finally:
        write(directory/'control.json', item)


def _members(output):
    result = {}
    for path in sorted(output.rglob('*')):
        if path.is_symlink():
            raise ValueError('research evidence must not contain symlinks')
        if path.is_file() and path.name != '.DS_Store' and path != output/'complete.json':
            result[str(path.relative_to(output))] = sha(path)
    return result


def _commit(output, record):
    # Atomic, no-replace final marker. Unsupported hardlinks fail closed; no
    # adoption/overwrite of an older or crash-left reservation.
    fd, name = tempfile.mkstemp(prefix='.completion-', dir=output)
    temporary = Path(name)
    try:
        with os.fdopen(fd, 'wb') as handle:
            handle.write(canonical(record).encode())
            handle.flush()
            os.fsync(handle.fileno())
        os.link(temporary, output/'complete.json')
        _sync_directory(output)
    finally:
        temporary.unlink(missing_ok=True)


def run_controls(output, preflight):
    cohort, catalog, snapshot = verify_preflight(preflight)  # Before reservation.
    output = owned(output)
    output.mkdir(parents=True, exist_ok=False)
    write(output/'preflight.json', snapshot)
    enrolled = cells(cohort)
    records = []
    try:
        for row, profile, mask, name in enrolled:
            records.append(_run_cell(row, profile, mask, name, output, catalog))
    except BaseException as exc:
        completed = {r['id'] for r in records}
        for row, profile, mask, name in enrolled:
            if name in completed:
                continue
            path = output/name/'control.json'
            records.append(read(path) if path.exists() else {'id': name, 'status': 'not-executed'})
        write(output/'interrupted-run.json', {'schema': 'dvbfixer.cycle-cohort-incomplete.v1',
            'status': 'interrupted' if _interrupt(exc) else 'aborted', 'reason': type(exc).__name__+':'+str(exc),
            'declared_cells': cohort['declared_cells'], 'controls': records, 'native_scoring_complete': False})
        raise
    verify_preflight(output/'preflight.json')
    summary = {'schema': 'dvbfixer.cycle-cohort-controls.v1', 'declared_cells': cohort['declared_cells'],
        'source_systems': cohort['source_systems'], 'controls': records, 'production_enabled': False,
        'H_or_native_general_quality_qualified': False}
    write(output/'summary.json', summary)
    _commit(output, {'schema': 'dvbfixer.cycle-cohort-complete.v1', 'members': _members(output),
                     'protocol_sha256': PROTOCOL_SHA256, 'ledger_sha256': LEDGER_SHA256})
    return summary


@contextlib.contextmanager
def termination_guard():
    previous = signal.getsignal(signal.SIGTERM)
    def terminate(signum, frame):
        raise KeyboardInterrupt('research runner received SIGTERM')
    signal.signal(signal.SIGTERM, terminate)
    try:
        yield
    finally:
        signal.signal(signal.SIGTERM, previous)


def _readback_r1(source, directory, state):
    try:
        problem = compile_cycle_problem(source.request, source.anchors, extra_constraints=source.extra)
    except ContractError as exc:
        same(state, {'status': 'refused', 'reason': str(exc)}, 'R1 problem refusal')
        if set(directory.iterdir()) != {directory/'status.json'}:
            raise ValueError('R1 refused problem has unexpected payloads')
        return
    same(dto(directory/'problem.json', CycleConstructionProblem), problem, 'R1 problem binding')
    metadata = bind_cycle_source(problem, source.prepared)
    same(dto(directory/'metadata.json', CycleSourceMetadata), metadata, 'R1 source metadata')
    initializer = dto(directory/'initializer.json', CycleInitializerRecord)
    if initializer.problem.digest != problem.digest or audit_cycle_initializer(initializer):
        raise ValueError('R1 initializer audit')
    if initializer.status != 'initialized-unvalidated':
        same(state, {'status': initializer.status, 'reason': initializer.reason}, 'R1 initializer refusal')
        if (directory/'result.json').exists() or (directory/'plan.json').exists():
            raise ValueError('R1 refused initializer executed')
        return
    initial = tuple(measure_cycle_geometry(problem, source.prepared, metadata, s.additions, phase='initial')
                    for s in initializer.starts)
    same(read(directory/'initial.json'), initial, 'R1 initial geometry')
    try:
        expected = compile_cycle_solve_plan(initializer, source.prepared, metadata)
    except CycleSolvePlanError as exc:
        same(state, {'status': 'unavailable' if str(exc).endswith('unavailable') else 'refused',
                     'reason': str(exc)}, 'R1 numerical preflight refusal')
        if (directory/'result.json').exists() or (directory/'plan.json').exists():
            raise ValueError('R1 refused plan executed')
        return
    plan = dto(directory/'plan.json', CycleSolvePlan)
    same(plan, expected, 'R1 plan binding')
    result = dto(directory/'result.json', CycleConstructionResult)
    report = dto(directory/'audit.json', CycleConstructionAudit)
    audit_cycle_construction(plan, source.prepared, result, report)
    for branch in result.branches:
        if (directory/f'branch-{branch.index:02d}.json').read_bytes() != record_bytes(branch):
            raise ValueError('R1 durable branch binding')
    same(state, {'status': report.status, 'reason': 'all-eight-numerical-and-independent-audit-outcomes-retained'},
         'R1 arm status')


def _readback_original(source, directory, state):
    try:
        plan = compile_peptide_request_plan(source.request, HEAVY_POLICY)
    except PlanCompilationError as exc:
        same(state, {'status': 'refused', 'reason': str(exc), 'proposal_called': False}, 'original plan refusal')
        return
    same(dto(directory/'plan.json', GeometryPlan), plan, 'original plan binding')
    result = dto(directory/'result.json', ProposalResult)
    if result.plan_digest != plan.digest or result.admission != proposal_admission(source.request, plan):
        raise ValueError('original admission binding')
    for phase in ('raw', 'rounded'):
        candidate = getattr(result, phase)
        if candidate is not None:
            same(audit_candidate(source.request, plan, candidate), getattr(result, phase+'_audit'), 'original candidate audit')
    same(state, {'status': result.status, 'reason': result.reason, 'proposal_called': True}, 'original arm status')


def _readback_template(source, directory, state):
    masked, removed = masked_probe_source(source.prepared, source.request)
    if (directory/'masked.pdb').read_bytes() != masked:
        raise ValueError('template masked byte transport')
    same(read(directory/'removed.json'), removed, 'template removed records')
    if not state.get('transport_returned'):
        if (state.get('status') != 'refused' or state.get('exception') not in {'ChiralityError', 'ValueError'}
                or state.get('exception') == 'ValueError' and state.get('reason') not in TEMPLATE_REFUSALS
                or (directory/'result.json').exists()):
            raise ValueError('template retained exception binding')
        # An exception is trusted execution evidence, NOT a reproducible geometry
        # verdict. Do not rerun PDBFixer to manufacture its missing transport.
        return
    result = dto(directory/'result.json', SeededHeavyBaseline)
    audit_seeded_baseline(source.request, masked, result)
    same(state, {'status': result.status, 'reason': result.reason, 'transport_returned': True}, 'template arm status')


def readback_controls(output):
    """Authenticate saved evidence and remeasure; never construct coordinates."""
    output = owned(output)
    if output.is_symlink() or not (output/'complete.json').is_file():
        raise ValueError('completed research manifest required; partial runs are not results')
    manifest = read(output/'complete.json')
    same(manifest, {'schema': 'dvbfixer.cycle-cohort-complete.v1', 'members': _members(output),
        'protocol_sha256': PROTOCOL_SHA256, 'ledger_sha256': LEDGER_SHA256}, 'completion member/hash mismatch')
    cohort, catalog, _ = verify_preflight(output/'preflight.json')
    records = []
    for row, profile, mask, name in cells(cohort):
        directory = output/name
        item = read(directory/'control.json')
        same({k: item[k] for k in ('id', 'source', 'parent', 'state', 'mask')},
             dict(id=name, source=row['id'], parent=profile['parent'], state=profile['state'], mask=mask), 'cell enrollment')
        if (directory/'original.pdb').read_bytes() != source_bytes(row):
            raise ValueError('cell original source bytes')
        stages = ['source-start']
        def emit(stage, value, directory=directory):
            same(read(directory/('source-'+stage+'.json')), value, 'saved source adapter evidence')
        try:
            source = prepare_cell(row, profile, mask, catalog, emit)
        except ContractError as exc:
            status = 'absent' if isinstance(exc, CellAbsent) else 'source-refused'
            same((item['status'], item['reason']), (status, str(exc)), 'source refusal binding')
            same(item['arms'], {a: {'status': 'not-executed'} for a in ARMS}, 'source refusal arm execution')
            stages.append(status)
            if any((directory/a).exists() for a in ARMS) or (directory/'reference.json').exists():
                raise ValueError('source-refused cell executed/scored')
        else:
            same(read(directory/'source.json'), source_snapshot(source), 'source request/proof binding')
            if (directory/'prepared.pdb').read_bytes() != source.prepared:
                raise ValueError('prepared source bytes')
            stages.append('source-admitted')
            for arm, audit in (('r1', _readback_r1), ('original', _readback_original), ('seeded-PDBFixer', _readback_template)):
                state = read(directory/arm/'status.json')
                same(item['arms'][arm], state, 'cell arm status cache')
                if state['status'] == 'unavailable' and 'exception' in state:
                    if state['exception'] != 'ModuleNotFoundError':
                        raise ValueError('undeclared unavailable exception')
                else:
                    audit(source, directory/arm, state)
                stages.extend((arm+'-start', arm+'-returned'))
            stages.extend(('reference-start', 'measured'))
            _audit_events(directory, stages)
            reference = extract_reference(source)
            same(read(directory/'reference.json'), reference, 'delayed reference binding')
            same(read(directory/'measurements.json'), measurements(source, directory, reference), 'common measurements')
            same((item['status'], item['reason']),
                 ('measured', 'three-independent-arms-completed-before-native-scoring'), 'measured cell state')
        _audit_events(directory, stages)
        records.append(item)
    expected = {'schema': 'dvbfixer.cycle-cohort-controls.v1', 'declared_cells': cohort['declared_cells'],
        'source_systems': cohort['source_systems'], 'controls': records, 'production_enabled': False,
        'H_or_native_general_quality_qualified': False}
    same(read(output/'summary.json'), expected, 'cohort summary binding')
    return expected


def _audit_events(directory, stages):
    actual_events = sorted((directory/'events').glob('*.json'))
    if [p.name for p in actual_events] != [f'{i:03d}.json' for i in range(len(stages))]:
        raise ValueError('event sequence denominator')
    for index, stage in enumerate(stages):
        same(read(actual_events[index]), {'index': index, 'stage': stage}, 'native extraction event order')


def summarize_controls(output):
    summary = readback_controls(output)
    paired = {}
    for phase in ('raw', 'rounded'):
        for comparator in ('original', 'seeded-PDBFixer'):
            available, excluded, deltas = [], [], []
            for item in summary['controls']:
                path = Path(output)/item['id']/'measurements.json'
                metrics = read(path) if path.exists() else {}
                left, right = metrics.get('r1-selected-'+phase, {}), metrics.get(comparator+'-'+phase, {})
                if 'rmsd_angstrom' not in left or 'rmsd_angstrom' not in right:
                    excluded.append(item['id'])
                    continue
                delta = left['rmsd_angstrom']-right['rmsd_angstrom']
                available.append(item['id'])
                deltas.append({'id': item['id'], 'r1_minus_comparator_rmsd_angstrom': delta})
            paired[phase+'-vs-'+comparator] = {'available_ids': available, 'excluded_ids': excluded,
                'deltas': deltas, 'worsened_ids': [d['id'] for d in deltas if d['r1_minus_comparator_rmsd_angstrom'] > 0],
                'median_delta_angstrom': statistics.median(d['r1_minus_comparator_rmsd_angstrom'] for d in deltas) if deltas else None}
    return {'declared_cells': summary['declared_cells'], 'paired': paired,
        'dependence': 'Three known systems; sites, nested masks and eight branches are dependent, not independent proteins or trials.',
        'scope': 'Descriptive phase-separated exact-name fixed-frame RMSD only; no reranking, statistical superiority, H/MD/public qualification.'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_mutually_exclusive_group(required=True)
    actions.add_argument('--preflight', type=Path)
    actions.add_argument('--run', type=Path)
    actions.add_argument('--readback', type=Path)
    actions.add_argument('--summary', type=Path)
    parser.add_argument('--junit', action='append', type=Path, default=[])
    parser.add_argument('--snapshot', type=Path)
    args = parser.parse_args()
    if args.preflight:
        result = make_preflight(args.preflight, args.junit)
    elif args.run:
        if not args.snapshot:
            parser.error('--run requires --snapshot')
        with termination_guard():
            result = run_controls(args.run, args.snapshot)
    elif args.readback:
        result = readback_controls(args.readback)
    else:
        result = summarize_controls(args.summary)
    print(canonical(result))


if __name__ == '__main__':
    main()
