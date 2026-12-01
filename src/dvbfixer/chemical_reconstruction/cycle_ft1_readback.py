"""Verify FT1 intrinsic unit evidence without a constructor, optimizer or source."""
from __future__ import annotations

import hashlib
import math
from pathlib import Path

from .cycle_ft1_audit import audit_ft1_plan, audit_ft1_records, audit_local_face_points
from .cycle_ft1_contract import FT1FamilyPlan, FT1Label
from .cycle_ft1_evidence import (
    CONTACT_KIND,
    CONTACT_PROFILE_SHA256,
    KIND,
    MAX_LINE,
    MAX_RUN,
    MAX_SIDECAR,
    SOURCE_KIND,
    SOURCE_PROFILE_SHA256,
    FT1BranchEvidence,
    junctions,
    line_bytes,
    radius_diagnostics,
)
from .cycle_s1_intrinsic_audit import audit_intrinsic_points
from .cycle_s1_intrinsic_contract import IntrinsicProblem
from .cycle_s1_intrinsic_geometry import numerical_vectors, unpack
from .cycle_s1_shape import Point2
from .cycle_solve_plan import record_bytes
from .research_decode import MAX_BYTES, decode_research_record, parse_research_json


def _check(ok: bool, reason: str) -> None:
    if not ok:
        raise ValueError("ft1-saved-" + reason)


def _payload(path: Path, limit: int) -> bytes:
    _check(not path.is_symlink() and path.is_file() and path.stat().st_size <= limit, "file-budget")
    with path.open("rb") as stream:
        data = stream.read(limit + 1)
    _check(len(data) <= limit, "file-budget")
    return data


def _iterations(data: bytes, evidence: FT1BranchEvidence, width: int) -> None:
    lines = data.splitlines(keepends=True)
    _check(len(lines) == evidence.checkpoints <= 600, "iteration-count")
    previous = (0, 0)
    for index, line in enumerate(lines):
        _check(len(line) <= MAX_LINE, "iteration-line-size")
        row = parse_research_json(line)
        if not isinstance(row, dict) or set(row) != {"index", "x", "objective_calls", "inequality_calls", "last_finite_kind"}:
            raise ValueError("ft1-saved-iteration-fields")
        obj, ineq = row["objective_calls"], row["inequality_calls"]
        _check(type(obj) is int and type(ineq) is int and previous[0] <= obj <= evidence.solver.objective_calls
               and previous[1] <= ineq <= evidence.solver.inequality_calls, "iteration-counters")
        previous = obj, ineq
        _check(type(row["index"]) is int and row["index"] == index and line == line_bytes(row)
               and type(row["x"]) is list and len(row["x"]) == width
               and all(type(v) is float for v in row["x"]), "iteration-vector-or-order")
        _check((row["last_finite_kind"] == "objective" and obj > 0)
               or (row["last_finite_kind"] == "inequality" and ineq > 0), "iteration-last-kind")


def _branch(problem: IntrinsicProblem, plan: FT1FamilyPlan, label: FT1Label, ev: FT1BranchEvidence,
            unavailable: str | None, exact_contact: bool) -> None:
    r, solver = ev.records, ev.solver
    c, s = label.candidate, label.orientation
    tree = plan.trees[c]
    _check((r.candidate, r.orientation, solver.candidate, solver.orientation) == (c, s, c, s)
           and r.plan_digest == plan.digest and solver.seed is None, "label-or-profile")
    _check(ev.radius_calls == sum(2 + len(t.midpoints) for t in r.radii) <= 924, "radius-work")
    _check(ev.radius_diagnostics == radius_diagnostics(r.radii), "radius-diagnostics")
    shared = tuple(d.edge for d in tree.dual)
    placed: dict[int, Point2] = {}
    refused = None
    if tree.status != "tree-metadata-only":
        refused = ("seed-refused" if tree.status == "target-polygon-refused" else "unsupported-face", tree.reason)
    elif unavailable:
        refused = "unavailable", unavailable
    else:
        outcomes = audit_ft1_records(problem, plan, r)
        _check(0 < len(r.radii) <= len(tree.faces), "radius-coverage")
        for i, trace in enumerate(r.radii):
            face = tree.faces[i]
            _check(trace.face == face.index, "radius-order")
            if outcomes[i] == "bracket-refused-no-points":
                _check(trace.lower.total <= math.tau and i == len(r.radii) - 1 == len(ev.local_faces),
                       "minor-arc-refusal")
                refused = "seed-refused", "minor-arc-face-family-unsupported"
                break
            _check(outcomes[i] == "complete-scalar-record-only" and i < len(ev.local_faces), "root-prefix")
            local = ev.local_faces[i]
            audit_local_face_points(face, trace.midpoints[-1], s, local)
            if i:
                transform = r.transports[i-1]
                _check(transform.face == face.index and transform.local_points == local
                       and {p.node: p.point for p in transform.prefix} == placed, "transform-prefix")
                local = transform.transformed_points
            placed.update(zip(face.walk, local, strict=True))
        _check(len(ev.local_faces) == len(r.radii) - int(refused is not None), "local-record-count")
        _check(len(r.transports) == max(0, len(ev.local_faces)-1), "transport-count")
        if not refused:
            _check(len(ev.local_faces) == len(tree.faces), "complete-assembly")
            for m in problem.metrics:
                if m.kind == "bond":
                    a, b = m.atoms
                    _check(abs(math.dist(placed[a], placed[b])-m.target) <= 1e-8*max(1., m.target), "edge-quality")
            embedding = problem.embeddings[c]
            a, b = embedding.faces[embedding.outer_face][:2]
            ax, ay = placed[a]
            dx, dy = placed[b][0]-ax, placed[b][1]-ay
            norm = math.hypot(dx, dy)
            for node, (gx, gy) in zip(problem.block.nodes, ev.gauged, strict=True):
                x, y = placed[node][0]-ax, placed[node][1]-ay
                _check(math.dist((gx, gy), ((x*dx+y*dy)/norm, (y*dx-x*dy)/norm)) <= 1e-10, "gauge-transport")
            initial = audit_intrinsic_points(problem, c, s, ev.gauged, exact_contact=exact_contact)
            _check(initial == solver.initial_audit, "seed-audit")
            if set(initial.findings) - {"metric-violation", "constraint-violation", "separation-violation"}:
                refused = "seed-refused", "ft1-global-shape-gauge-domain"
    _check(tuple((p.node, p.point) for p in ev.pregauge) == tuple(sorted(placed.items())), "pregauge")
    if not placed:
        _check(not (ev.local_faces or r.transports or ev.gauged), "unexpected-geometry")
    if tree.status != "tree-metadata-only" or unavailable:
        _check(not r.radii, "unexpected-radius")
    _check(ev.seed_junctions == junctions(problem, ev.gauged, shared)
           and ev.final_junctions == junctions(problem, solver.raw, shared), "junction-diagnostics")
    if refused:
        _check((solver.status, solver.reason) == refused and solver.solver_calls == 0
               and not (solver.raw or solver.rounded or solver.objective_calls or solver.inequality_calls
                        or ev.checkpoints) and all(v is None for v in (solver.raw_audit, solver.rounded_audit,
                        solver.returned_x, solver.success, solver.last_x, solver.final_inequalities,
                        solver.nit, solver.nfev, solver.njev, solver.solver_status)), "refusal")
        _check(solver.external_audits == int(bool(ev.gauged)) and bool(ev.gauged) == (solver.initial_audit is not None)
               and (not ev.gauged or refused[1] == "ft1-global-shape-gauge-domain"), "refused-seed")
        return
    _check(solver.status == "coordinates-returned" and solver.solver_calls == 1 and solver.external_audits == 3
           and solver.success is not None and solver.nit == ev.checkpoints and solver.nfev == solver.objective_calls
           and solver.njev is not None and solver.inequality_calls > 0, "solver-accounting")
    if solver.returned_x is None or solver.last_x is None:
        raise ValueError("ft1-saved-missing-return")
    _check(solver.raw == unpack(problem, c, solver.returned_x), "variable-transport")
    _check(solver.rounded == tuple((float(f"{x:.3f}"), float(f"{y:.3f}")) for x, y in solver.raw), "rounding")
    _check(solver.raw_audit == audit_intrinsic_points(problem, c, s, solver.raw, exact_contact=exact_contact)
           and solver.rounded_audit == audit_intrinsic_points(problem, c, s, solver.rounded, exact_contact=exact_contact), "final-audits")
    _check(solver.final_inequalities == numerical_vectors(problem, c, s, solver.returned_x)[1], "final-rows")
    last = numerical_vectors(problem, c, s, solver.last_x)
    _check(solver.last_values == last[int(solver.last_kind == "inequality")], "last-finite")


def verify_members(problem: IntrinsicProblem, directory: Path, manifest: object, *, exact_contact: bool = False,
                   source: bool = False) -> tuple[FT1BranchEvidence, ...]:
    fields = {"kind", "plan_digest", "members", "checkpoints", "radius_calls"}
    if exact_contact:
        fields.add("profile_sha256")
    if not isinstance(manifest, dict) or set(manifest) != fields:
        raise ValueError("ft1-saved-manifest")
    kind = SOURCE_KIND if source else CONTACT_KIND if exact_contact else KIND
    _check(manifest["kind"] == kind and (not source or exact_contact)
           and problem.origin_kind == ("source-bound-scalars" if source else "synthetic-geometric-scalars"), "unit-profile")
    if exact_contact:
        _check(manifest["profile_sha256"] == (SOURCE_PROFILE_SHA256 if source else CONTACT_PROFILE_SHA256), "contact-profile-pin")
    members = manifest["members"]
    count = 2*len(problem.embeddings)
    names = {"input.json", "runtime.json", "plan.json"} | {f"branch-{i:02}.json" for i in range(count)} | {
        f"iterations-{i:02}.ndjson" for i in range(count)}
    _check(isinstance(members, dict) and set(members) == names, "members")
    _check({p.name for p in directory.iterdir()} - {"manifest.json"} == names, "owned-files")
    _check(sum(p.stat().st_size for p in directory.iterdir()) <= MAX_RUN, "run-budget")

    def payload(name: str) -> bytes:
        data = _payload(directory/name, MAX_SIDECAR if name.endswith(".ndjson") else MAX_BYTES)
        _check(hashlib.sha256(data).hexdigest() == members[name], "member-hash")
        return data

    _check(payload("input.json") == record_bytes(problem), "scalar-authority")
    plan = decode_research_record(payload("plan.json"), FT1FamilyPlan)
    audit_ft1_plan(problem, plan)
    _check(manifest["plan_digest"] == plan.digest, "plan-digest")
    runtime = parse_research_json(payload("runtime.json"))
    if not isinstance(runtime, dict) or set(runtime) != {"environment", "unavailable"}:
        raise ValueError("ft1-saved-runtime")
    rows = dict(runtime["environment"])
    unavailable = runtime["unavailable"]
    _check(rows.get("method") == "SLSQP" and rows.get("jac") == "2-point" and
           rows.get("options") == '{"disp":false,"finite_diff_rel_step":1e-6,"ftol":1e-10,"maxiter":600,"workers":1}'
           and (isinstance(unavailable, str) or unavailable is None and
                {"python", "platform", "numpy", "scipy", "numpy_build", "slsqp_signature"} <= rows.keys()), "runtime-binding")
    results = []
    for i, label in enumerate(plan.labels):
        ev = decode_research_record(payload(f"branch-{i:02}.json"), FT1BranchEvidence)
        _branch(problem, plan, label, ev, unavailable, exact_contact)
        _iterations(payload(f"iterations-{i:02}.ndjson"), ev, 2*len(problem.block.nodes)-3)
        results.append(ev)
    _check(record_bytes(manifest["checkpoints"]) == record_bytes([r.checkpoints for r in results])
           and type(manifest["radius_calls"]) is int and manifest["radius_calls"] ==
           sum(r.radius_calls for r in results) <= 29568, "run-counters")
    return tuple(results)


def read_ft1_unit(problem: IntrinsicProblem, directory: Path, *, exact_contact: bool = False) -> tuple[FT1BranchEvidence, ...]:
    return verify_members(problem, directory, parse_research_json(_payload(directory/"manifest.json", MAX_BYTES)),
                          exact_contact=exact_contact)
