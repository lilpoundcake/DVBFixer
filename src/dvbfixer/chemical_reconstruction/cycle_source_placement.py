"""Private source placement; inputs re-opened before any placement dispatch."""
from __future__ import annotations

import hashlib
import math
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from .cycle_audit import round_cycle_additions
from .cycle_ft1_evidence import SOURCE_PROFILE_SHA256, OwnedRun
from .cycle_s1_intrinsic import intrinsic_environment
from .cycle_solve_plan import record_bytes
from .cycle_source_intrinsic import PlacementSource, read_source_intrinsic
from .cycle_source_placement_readback import verify_placement
from .cycle_source_pose import SourcePose
from .cycle_source_pose_audit import audit_source_return
from .cycle_source_vectors import SourceVectors, placement_objective
from .research_decode import parse_research_json


class PlacementFailure(ValueError):
    """Expected branch-local failure; other exceptions abort the run."""


def _checked_vectors(pose, vectors, x):
    try:
        return pose.vectors(vectors, x)
    except ValueError as exc:
        if str(exc) not in {"degenerate fixed geometry", "source-placement-nonfinite-vector"}:
            raise
        raise PlacementFailure(str(exc)) from exc


def _place(source, branch, index, evidence):
    try:
        pose = SourcePose(source.problem.source, source.admission, branch, index)
    except np.linalg.LinAlgError as exc:
        raise PlacementFailure("singular-dirichlet") from exc
    except ValueError as exc:
        if str(exc) not in {"source-placement-seed-domain", "source-placement-dirichlet-residual"}:
            raise
        raise PlacementFailure(str(exc)) from exc
    evidence["dirichlet"] = pose.dirichlet
    _solve_pose(source, branch, index, evidence, pose, pose.start)


def _solve_pose(source, branch, index, evidence, pose, parameters):
    vectors = SourceVectors(pose.context)
    calls = evidence["calls"]
    start = pose.additions(parameters)
    evidence.update(start=parameters.tolist(), start_additions=start)
    residual, hard, constants = _checked_vectors(pose, vectors, parameters)
    evidence.update(start_residual=residual.tolist(), start_active=hard.tolist(), constants=constants.tolist())
    if np.any(constants < 0):
        evidence.update(status="constant-conflict")
        return

    def evaluate(x, kind):
        calls[kind] += 1
        evidence["last_attempt"] = kind, x.tolist()
        if sum(calls.values()) > 100000:
            raise PlacementFailure("source-placement-callback-budget")
        residual, active, _ = _checked_vectors(pose, vectors, x)
        values = residual if kind == "objective" else active
        evidence["last_finite"] = (kind, x.copy(), values)
        return placement_objective(residual) if kind == "objective" else active

    def checkpoint(x):
        evidence["iterations"].append((x.tolist(), calls.copy()))

    result = minimize(lambda x: evaluate(x, "objective"), parameters, method="SLSQP", jac="2-point",
                      bounds=[(-8., 8.)]*3+[(-math.pi, math.pi)]*3+[(-8., 8.)]*(3*len(pose.flex)),
                      constraints=[{"type": "ineq", "fun": lambda x: evaluate(x, "inequality")}],
                      callback=checkpoint,
                      options=dict(maxiter=600, ftol=1e-10, finite_diff_rel_step=1e-6, workers=1, disp=False))
    x = result.x
    evidence.update(success=bool(result.success), solver_status=int(result.status), message=str(result.message),
                    nit=int(result.nit), nfev=int(result.nfev), njev=int(result.njev))
    if x.shape != pose.start.shape or not np.isfinite(x).all():
        raise PlacementFailure("invalid-source-placement-return")
    raw = pose.additions(x)
    rounded = round_cycle_additions(raw)
    residual, active, _ = _checked_vectors(pose, vectors, x)
    audits, findings = audit_source_return(source, branch, index, x, raw, rounded)
    movement = max(math.dist(a.angstrom, b.angstrom) for a, b in zip(raw, start, strict=True))
    evidence.update(status="accepted" if result.success and not findings else "rejected",
                    x=x.tolist(), raw=raw, rounded=rounded, audits=audits, findings=findings,
                    residual=residual.tolist(), active=active.tolist(), movement=movement,
                    objective=placement_objective(residual))


def run_source_placement(source: PlacementSource, parent: Path, directory: Path):
    parent_hash = hashlib.sha256((parent/"manifest.json").read_bytes()).hexdigest()
    branches = read_source_intrinsic(source, parent)
    runtime, unavailable = intrinsic_environment()
    run = OwnedRun(directory)
    run.write("runtime.json", dict(environment=runtime, unavailable=unavailable))
    run.write("admission.json", source.admission)
    ranks = []
    for i, record in enumerate(branches):
        branch = record.solver
        for index in range(8):
            evidence = dict(candidate=branch.candidate, orientation=branch.orientation, index=index,
                            calls=dict(objective=0, inequality=0), iterations=[])
            try:
                if not (branch.success and branch.raw_audit and branch.raw_audit.passed
                        and branch.rounded_audit and branch.rounded_audit.passed):
                    evidence.update(status="intrinsic-not-qualified", reason=branch.reason)
                elif unavailable:
                    evidence.update(status="unavailable", reason=unavailable)
                else:
                    _place(source, branch, index, evidence)
            except PlacementFailure as exc:
                evidence.update(status="numerical-failure", reason=str(exc))
            except (Exception, KeyboardInterrupt) as exc:
                evidence.update(status="aborted", reason=f"{type(exc).__name__}:{exc}")
                raise
            finally:
                if "last_finite" in evidence:
                    kind, x, values = evidence["last_finite"]
                    evidence["last_finite"] = kind, x.tolist(), values.tolist()
                run.write(f"placement-{i:02}-{index}.json", evidence)
            if evidence["status"] == "accepted":
                ranks.append((evidence["objective"], evidence["movement"], i, index))
    selected = min(ranks)[2:] if ranks else None
    if hashlib.sha256((parent/"manifest.json").read_bytes()).hexdigest() != parent_hash:
        raise ValueError("source-placement-parent-changed")
    manifest = dict(kind="private-source-placement-control-v1", selected=selected, parent_sha256=parent_hash,
                    profile_sha256=SOURCE_PROFILE_SHA256, members=dict(run.members))
    verify_placement(source, branches, directory, manifest, parent_hash)
    run.write("manifest.json", manifest)
    return selected


def replay_source_seeds(source: PlacementSource, parent: Path, directory: Path):
    """Separate deterministic replay, never an optimizer start or independent trial."""
    from .cycle_source_placement_readback import read_source_placement

    read_source_placement(source, parent, directory)
    branches = read_source_intrinsic(source, parent)
    replayed = 0
    for i, record in enumerate(branches):
        for index in range(8):
            row = parse_research_json((directory/f"placement-{i:02}-{index}.json").read_bytes())
            if row["status"] in {"unavailable", "intrinsic-not-qualified"}:
                continue
            try:
                pose = SourcePose(source.problem.source, source.admission, record.solver, index)
            except (ValueError, np.linalg.LinAlgError) as exc:
                reason = "singular-dirichlet" if isinstance(exc, np.linalg.LinAlgError) else str(exc)
                if row["status"] != "numerical-failure" or reason != row["reason"]:
                    raise ValueError("source-placement-refusal-replay") from exc
            else:
                if (pose.start.tolist() != row["start"] or pose.dirichlet != row["dirichlet"] or
                        record_bytes(pose.additions(pose.start)) != record_bytes(row["start_additions"])):
                    raise ValueError("source-placement-start-replay")
            replayed += 1
    return replayed
