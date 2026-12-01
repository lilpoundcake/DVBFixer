"""Synthetic FT1 implementation controls, without source placement or native data."""
import hashlib
import json
import math

import pytest

from dvbfixer.chemical_reconstruction import cycle_ft1_evidence as evidence
from dvbfixer.chemical_reconstruction import cycle_ft1_seed as seed
from dvbfixer.chemical_reconstruction import cycle_ft1_unit as unit
from dvbfixer.chemical_reconstruction.cycle_ft1_readback import read_ft1_unit
from dvbfixer.chemical_reconstruction.cycle_s1_intrinsic import IntrinsicTracker, read_intrinsic
from dvbfixer.chemical_reconstruction.cycle_solve_plan import record_bytes
from tests.test_chemical_reconstruction_ft1_contract import ROWS, problem_for


@pytest.mark.parametrize("row", ROWS, ids=[r["id"] for r in ROWS])
def test_complete_synthetic_unit(row, tmp_path, monkeypatch, request):
    p = problem_for(row)
    path = tmp_path/"unit"
    branches = unit.run_ft1_unit(p, path)
    assert len(branches) == 2*len(p.embeddings)
    request.node.user_properties.append(("outcomes", json.dumps([dict(candidate=b.solver.candidate, sign=b.solver.orientation,
        calls=b.solver.solver_calls, reason=b.solver.reason, passed=b.solver.intrinsic_passed,
        initial=b.solver.initial_audit.findings if b.solver.initial_audit else None,
        raw=b.solver.raw_audit.findings if b.solver.raw_audit else None, rounded=b.solver.rounded_audit.findings
        if b.solver.rounded_audit else None, radius_calls=b.radius_calls, iterations=b.checkpoints) for b in branches])))
    def forbidden(*args, **kwargs):
        pytest.fail("readback executed a numerical producer")
    for obj, name in ((unit, "initialize"), (unit, "_solve"), (seed, "_radius"), (unit, "compile_ft1_plan")):
        monkeypatch.setattr(obj, name, forbidden)
    assert read_ft1_unit(p, path) == branches
    with pytest.raises(ValueError):
        read_intrinsic(p, path)
    with pytest.raises(FileExistsError):
        evidence.OwnedRun(path)


def test_missing_effective_options_refuses_before_radii(tmp_path, monkeypatch):
    p = problem_for()
    runtime, _ = unit.intrinsic_environment()
    monkeypatch.setattr(unit, "intrinsic_environment", lambda: (runtime, "unsupported-effective-SLSQP-options"))
    monkeypatch.setattr(unit, "initialize", lambda *args: pytest.fail("unavailable attempted seed"))
    branches = unit.run_ft1_unit(p, tmp_path/"unavailable")
    assert all(b.solver.status == "unavailable" and not b.radius_calls for b in branches)


def test_source_requests_refused_before_reservation(tmp_path):
    from dvbfixer.chemical_reconstruction.cycle_s1_intrinsic_contract import (
        source_intrinsic_problem,
    )
    from tests.test_chemical_reconstruction_cycle_s1 import source_plan
    _, _, plan = source_plan("TRP")
    path = tmp_path/"source"
    with pytest.raises(ValueError, match="synthetic"):
        unit.run_ft1_unit(source_intrinsic_problem(plan.intrinsic), path)
    assert not path.exists()


@pytest.mark.parametrize("counts", [(66, 66, 66), (924, 924, 0), (29568, 0, 0)])
def test_radius_budget(counts):
    budget = seed.RadiusBudget(*counts)
    with pytest.raises(seed.FT1Limit):
        budget.charge()
    assert (budget.plan, budget.label, budget.face) == tuple(n+1 for n in counts)


@pytest.mark.parametrize("fault", ["nonfinite", "record", "line", "branch", "run"])
def test_callback_limits_without_evaluation(tmp_path, fault, monkeypatch):
    p = problem_for()
    tracker = IntrinsicTracker(p, 0, 1)
    run = evidence.OwnedRun(tmp_path/"unit")
    with (run.path/"sidecar").open("xb") as stream:
        trace = evidence.MajorIterations(run, stream, tracker)
        vector = [0.] * (2*len(p.block.nodes)-3)
        if fault == "nonfinite":
            vector[-1] = math.nan
        elif fault == "record":
            trace.calls = 600
        elif fault == "line":
            monkeypatch.setattr(evidence, "line_bytes", lambda value: bytes(4097))
        elif fault == "branch":
            trace.size = evidence.MAX_SIDECAR
        else:
            run.size = evidence.MAX_RUN
        with pytest.raises((ValueError, seed.FT1Limit)):
            trace.callback(vector)
        assert stream.tell() == tracker.objective_calls == tracker.inequality_calls == 0
        assert trace.calls == (601 if fault == "record" else 1)


def test_interrupted_child_retains_prefix(tmp_path, monkeypatch):
    def interrupt(*args):
        raise KeyboardInterrupt
    monkeypatch.setattr(seed, "_transport", interrupt)
    path = tmp_path/"unit"
    with pytest.raises(KeyboardInterrupt):
        unit.run_ft1_unit(problem_for(ROWS[2]), path)
    partial = json.loads((path/"aborted.json").read_bytes())
    assert len(partial["journal"]["local_faces"]) == 2
    assert partial["journal"]["placed"] and partial["solver"]["solver_calls"] == 0
    assert not (path/"manifest.json").exists()


def test_callback_duplicate_and_inclusive_limits(tmp_path, monkeypatch):
    tracker = IntrinsicTracker(problem_for(), 0, 1)
    run = evidence.OwnedRun(tmp_path/"unit")
    with (run.path/"sidecar").open("xb") as stream:
        trace = evidence.MajorIterations(run, stream, tracker)
        vector = [0.] * (2*len(tracker.problem.block.nodes)-3)
        trace.callback(vector)
        trace.callback(vector)
        assert trace.calls == 2 and tracker.objective_calls == tracker.inequality_calls == 0
        trace.calls = 599
        trace.size = evidence.MAX_SIDECAR - 4096
        run.size = evidence.MAX_RUN - 4096
        monkeypatch.setattr(evidence, "line_bytes", lambda value: bytes(4096))
        trace.callback(vector)
        assert (trace.calls, trace.size, run.size) == (600, evidence.MAX_SIDECAR, evidence.MAX_RUN)


def test_interrupted_callback_retains_last_durable_iteration(tmp_path, monkeypatch):
    old_callback = evidence.MajorIterations.callback
    def interrupt(trace, xk):
        old_callback(trace, xk)
        raise KeyboardInterrupt
    monkeypatch.setattr(evidence.MajorIterations, "callback", interrupt)
    path = tmp_path/"unit"
    with pytest.raises(KeyboardInterrupt):
        unit.run_ft1_unit(problem_for(), path)
    partial = json.loads((path/"aborted.json").read_bytes())
    assert partial["iteration_attempts"] == partial["solver"]["solver_calls"] == 1
    assert json.loads((path/"iterations-00.ndjson").read_bytes())["index"] == 0
    assert not (path/"manifest.json").exists()


@pytest.fixture(scope="module")
def saved(tmp_path_factory):
    p = problem_for(ROWS[2])
    path = tmp_path_factory.mktemp("ft1")/"complete"
    branches = unit.run_ft1_unit(p, path)
    index = next(i for i, ev in enumerate(branches) if ev.solver.solver_calls)
    return p, path, index


@pytest.mark.parametrize("field", ["gauge", "prefix", "rounding", "return", "midpoint", "trace", "trace_count", "digest"])
def test_resealed_mutations_rejected(tmp_path, saved, field):
    import shutil
    p, original, i = saved
    path = tmp_path/"copy"
    shutil.copytree(original, path)
    manifest = json.loads((path/"manifest.json").read_bytes())
    name = f"branch-{i:02}.json"
    obj = json.loads((path/name).read_bytes())
    if field == "gauge":
        obj["gauged"][2][1] += .2
    elif field == "prefix":
        obj["records"]["transports"][0]["prefix"][0]["point"][1] += .2
    elif field == "rounding":
        obj["solver"]["rounded"][0][0] += .001
    elif field == "return":
        obj["solver"]["returned_x"][0] += .1
    elif field == "midpoint":
        obj["records"]["radii"][0]["midpoints"][2]["radius"] += .001
    elif field == "trace_count":
        manifest["checkpoints"][i] += 1
    if field in {"trace", "digest"}:
        name = f"iterations-{i:02}.ndjson"
        lines = (path/name).read_bytes().splitlines(keepends=True)
        data = b"".join(lines[1:])
    else:
        data = record_bytes(obj)
    (path/name).write_bytes(data)
    if field != "digest":
        manifest["members"][name] = hashlib.sha256(data).hexdigest()
    (path/"manifest.json").write_bytes(record_bytes(manifest))
    with pytest.raises(ValueError):
        read_ft1_unit(p, path)
