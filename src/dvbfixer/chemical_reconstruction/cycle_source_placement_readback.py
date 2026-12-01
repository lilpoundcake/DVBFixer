"""Rebind private placement records without dispatch, fitting or solving a seed."""
from __future__ import annotations

import hashlib
import math
from pathlib import Path
from statistics import median

import numpy as np
from scipy.spatial.transform import Rotation

from .contracts import Observation
from .cycle_ft1_evidence import MAX_RUN, SOURCE_PROFILE_SHA256
from .cycle_ft1_readback import _payload
from .cycle_solve_plan import record_bytes
from .cycle_source_intrinsic import read_source_intrinsic
from .cycle_source_pose_audit import audit_source_return, transport_parameters
from .cycle_source_vectors import SourceVectors, placement_objective
from .research_decode import MAX_BYTES, decode_research_record, parse_research_json


def _check(condition, detail):
    if not condition:
        raise ValueError("source-placement-readback:"+detail)


def _verified_objective(row):
    objective = placement_objective(row["residual"])
    _check(row["objective"] == objective, "objective")
    return objective


def _observations(values):
    return tuple(decode_research_record(record_bytes(o), Observation) for o in values)


def _parameters(row, name, context, ring):
    x = np.asarray(row[name], dtype=float)
    _check(x.shape == (6+3*(len(context.generated)-len(ring)),) and np.isfinite(x).all(), name)
    return x


def _vectors(source, branch, index, x, additions, row, prefix):
    context = source.admission.context
    ring, flex, frame, origin, _, _, expected = transport_parameters(source, branch, index, x)
    _check(tuple(a.identity for a in additions) == context.generated, "coordinate-order")
    world = np.array([a.angstrom for a in additions])
    order = ring+flex
    _check(np.allclose(world, expected[[order.index(a) for a in context.generated]],
                       rtol=0, atol=1e-10), "parameter-transport")
    residual, hard, constants = SourceVectors(context).evaluate(world, (world-origin) @ frame)
    _check(np.array_equal(residual, row[prefix+"residual"]) and
           np.allclose(hard, row[prefix+"active"], atol=1e-12, rtol=0), "objective-or-hard-vector")
    return constants


def _seed(source, branch, index, row):
    view, context = source.admission.intrinsic, source.admission.context
    x = _parameters(row, "start", context, view.atoms)
    ring, flex, frame, origin, _, _, expected = transport_parameters(source, branch, index, x)
    sign = 1 if index < 4 else -1
    angle = index % 4*math.pi/2
    scale = median(m.target for m in view.metrics if m.kind == "bond")
    translation = scale*np.array([2., sign*.5*math.cos(angle), sign*.5*math.sin(angle)])
    _check(np.array_equal(x[:3], translation) and not x[3:6].any(), "seed-translation-or-rotation")
    fixed = {o.identity: o.angstrom for o in context.observations}
    fixed.update(zip(ring, expected[:len(ring)], strict=True))
    data = row["dirichlet"]
    centres = np.asarray(data["centres"]).reshape(len(flex), 3)
    for i, atom in enumerate(flex):
        coeff = np.zeros(len(flex))
        rhs = np.zeros(3)
        lengths = []
        for m in context.metrics:
            if m.kind == "bond" and atom in m.atoms:
                other, = (a for a in m.atoms if a != atom)
                w = 1/m.target**2
                lengths.append(m.target)
                coeff[i] += w
                if other in flex:
                    coeff[flex.index(other)] -= w
                else:
                    rhs += w*((fixed[other]-np.array(origin)) @ frame)
        theta = math.tau*(i+1)/(len(flex)+1)
        offset = sign*median(lengths)/2*Rotation.from_rotvec([angle, 0., 0.]).apply(
            [math.cos(theta), math.sin(theta), (-1)**i/2])
        _check(np.array_equal(coeff, data["matrix"][i]) and np.allclose(rhs, data["rhs"][i], rtol=0, atol=1e-10)
               and np.max(np.abs(coeff @ centres-rhs)) <= 1e-10
               and np.allclose(offset, data["offsets"][i], atol=1e-12, rtol=0)
               and np.allclose(centres[i]+offset, x[6+3*i:9+3*i], atol=1e-12, rtol=0), "dirichlet")
    start = _observations(row["start_additions"])
    constants = _vectors(source, branch, index, x, start, row, "start_")
    _check(np.array_equal(constants, row["constants"]), "constant-rows")
    return start, constants


def verify_placement(source, branches, directory, manifest, parent_hash):
    _check(set(manifest) == {"kind", "selected", "parent_sha256", "profile_sha256", "members"} and
           manifest["profile_sha256"] == SOURCE_PROFILE_SHA256 and
           manifest["kind"] == "private-source-placement-control-v1" and
           manifest["parent_sha256"] == parent_hash, "profile-or-parent")
    return _verify_members(source, branches, directory, manifest, _seed)


def _verify_members(source, branches, directory, manifest, verify_seed):
    members = manifest["members"]
    names = {f"placement-{i:02}-{j}.json" for i in range(len(branches)) for j in range(8)}
    names.update(("runtime.json", "admission.json"))
    _check(set(members) == names == {p.name for p in directory.iterdir()}-{"manifest.json"}, "members")
    _check(sum(p.stat().st_size for p in directory.iterdir()) <= MAX_RUN, "run-budget")

    def payload(name):
        data = _payload(directory/name, MAX_BYTES)
        _check(hashlib.sha256(data).hexdigest() == members[name], "member-hash")
        return data

    runtime = parse_research_json(payload("runtime.json"))
    environment = dict(runtime["environment"])
    _check(environment["method"] == "SLSQP" and environment["jac"] == "2-point" and
           environment["options"] == '{"disp":false,"finite_diff_rel_step":1e-6,"ftol":1e-10,"maxiter":600,"workers":1}',
           "runtime-options")
    _check(payload("admission.json") == record_bytes(source.admission), "source-admission")
    context, view = source.admission.context, source.admission.intrinsic
    ranks = []
    for i, evidence in enumerate(branches):
        branch = evidence.solver
        qualified = branch.success and branch.raw_audit.passed and branch.rounded_audit.passed
        for j in range(8):
            row = parse_research_json(payload(f"placement-{i:02}-{j}.json"))
            status = row["status"]
            _check((row["candidate"], row["orientation"], row["index"]) ==
                   (branch.candidate, branch.orientation, j), "label")
            calls = row["calls"]
            _check(set(calls) == {"objective", "inequality"} and
                   all(type(v) is int and v >= 0 for v in calls.values()) and sum(calls.values()) <= 100001,
                   "callback-budget")
            if not qualified or runtime["unavailable"]:
                _check(status == ("intrinsic-not-qualified" if not qualified else "unavailable") and
                       not any(calls.values()) and not row["iterations"], "unattempted")
                continue
            if status == "numerical-failure":
                _check(row["reason"] in {"singular-dirichlet", "source-placement-seed-domain",
                       "source-placement-dirichlet-residual", "invalid-source-placement-return",
                       "degenerate fixed geometry", "source-placement-nonfinite-vector",
                       "source-placement-callback-budget"} and "raw" not in row, "failed-branch")
                if row["reason"] == "source-placement-callback-budget":
                    _check(sum(calls.values()) == 100001, "budget-refusal")
                continue
            start, constants = verify_seed(source, branch, j, row)
            if np.any(constants < 0):
                _check(status == "constant-conflict" and not any(calls.values()), "constant-conflict")
                continue
            # SLSQP may advance its major-iteration count without invoking the
            # callback for each increment (including on unsuccessful returns).
            _check(row["nfev"] == calls["objective"] and calls["inequality"] > 0
                   and len(row["iterations"]) <= row["nit"] <= 600, "solver-accounting")
            previous = dict(objective=0, inequality=0)
            for iterate, counters in row["iterations"]:
                _check(len(iterate) == len(row["start"]) and np.isfinite(iterate).all() and
                       all(type(counters[k]) is int and previous[k] <= counters[k] <= calls[k]
                           for k in previous), "iteration-counters")
                previous = counters
            kind, last_x, values = row["last_finite"]
            _check(row["last_attempt"] == [kind, last_x] and kind in calls and calls[kind] > 0,
                   "last-callback")
            _, flex, frame, origin, _, _, expected = transport_parameters(source, branch, j, np.asarray(last_x))
            order = [a.identity for a in view.atoms]+flex
            world = expected[[order.index(a) for a in context.generated]]
            residual, hard, _ = SourceVectors(context).evaluate(world, (world-origin) @ frame)
            _check(np.allclose(values, residual if kind == "objective" else hard, rtol=0, atol=1e-10),
                   "last-callback-values")
            x = _parameters(row, "x", context, view.atoms)
            raw, rounded = map(_observations, (row["raw"], row["rounded"]))
            _vectors(source, branch, j, x, raw, row, "")
            reports, findings = audit_source_return(source, branch, j, x, raw, rounded)
            _check(record_bytes(reports) == record_bytes(row["audits"]) and list(findings) == row["findings"],
                   "physical-audits")
            objective = _verified_objective(row)
            movement = max(math.dist(a.angstrom, b.angstrom) for a, b in zip(raw, start, strict=True))
            _check(row["movement"] == movement and
                   row["success"] is (row["solver_status"] == 0) and
                   status == ("accepted" if row["success"] and not findings else "rejected"), "decision")
            if status == "accepted":
                ranks.append((objective, movement, i, j))
    selected = min(ranks)[2:] if ranks else None
    _check(record_bytes(selected) == record_bytes(manifest["selected"]), "selection")
    return selected


def read_source_placement(source, parent: Path, directory: Path):
    branches = read_source_intrinsic(source, parent)
    manifest = parse_research_json(_payload(directory/"manifest.json", MAX_BYTES))
    parent_hash = hashlib.sha256(_payload(parent/"manifest.json", MAX_BYTES)).hexdigest()
    return verify_placement(source, branches, directory, manifest, parent_hash)
