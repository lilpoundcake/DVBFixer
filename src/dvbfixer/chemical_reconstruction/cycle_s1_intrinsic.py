"""Private intrinsic SLSQP execution with exclusive diagnostic evidence, no placement."""
from __future__ import annotations

import contextlib
import hashlib
import inspect
import io
import math
import os
import platform
from collections.abc import Sequence
from dataclasses import replace
from pathlib import Path
from typing import Literal

from .contracts import _number
from .cycle_s1_intrinsic_audit import audit_intrinsic_points
from .cycle_s1_intrinsic_contract import (
    IntrinsicBranch,
    IntrinsicNumericalError,
    IntrinsicProblem,
    IntrinsicResult,
)
from .cycle_s1_intrinsic_geometry import (
    SeedAborted,
    SeedFailure,
    make_intrinsic_seed,
    numerical_vectors,
    pack,
    unpack,
    variable_bounds,
    vector_counts,
)
from .cycle_solve_plan import record_bytes


def intrinsic_environment() -> tuple[tuple[tuple[str, str], ...], str | None]:
    rows = [("python",platform.python_version()),("platform",platform.platform()),
            ("method","SLSQP"),("jac","2-point"),
            ("options",'{"disp":false,"finite_diff_rel_step":1e-6,"ftol":1e-10,"maxiter":600,"workers":1}')]
    try:
        import numpy as np
        import scipy
        from scipy.optimize._slsqp_py import _minimize_slsqp
    except ModuleNotFoundError as exc:
        if (exc.name or "").split('.')[0] not in {"numpy","scipy"}:
            raise
        return tuple(rows), "dependency-unavailable:"+str(exc)
    output = io.StringIO()
    with contextlib.redirect_stdout(output):
        np.show_config()
    rows.extend((("numpy",np.__version__),("scipy",scipy.__version__),("numpy_build",output.getvalue())))
    signature = inspect.signature(_minimize_slsqp)
    rows.append(("slsqp_signature",str(signature)))
    if not {"workers","finite_diff_rel_step","maxiter","ftol","disp"} <= set(signature.parameters):
        return tuple(rows), "unsupported-effective-SLSQP-options"
    return tuple(rows), None


class IntrinsicTracker:
    """One shared objective+inequality budget; blocked call counted, not evaluated."""

    def __init__(self, problem: IntrinsicProblem, candidate: int, orientation: int) -> None:
        self.problem, self.candidate, self.orientation = problem, candidate, orientation
        self.objective_calls = self.inequality_calls = 0
        self.last_x: tuple[float, ...] | None = None
        self.last_values: tuple[float, ...] | None = None
        self.last_kind: Literal["objective", "inequality"] | None = None

    def evaluate(self, kind: Literal["objective", "inequality"], values: Sequence[float]) -> tuple[float, ...]:
        if kind == "objective":
            self.objective_calls += 1
        else:
            self.inequality_calls += 1
        if self.objective_calls+self.inequality_calls > 100000:
            raise IntrinsicNumericalError("s1-intrinsic-callback-budget:blocked-100001")
        if any(not _number(v) for v in values):
            raise IntrinsicNumericalError("s1-intrinsic-invalid-callback-vector")
        x = tuple(float(v) for v in values)
        residuals, hard = numerical_vectors(self.problem,self.candidate,self.orientation,x)
        result = residuals if kind == "objective" else hard
        self.last_x, self.last_values, self.last_kind = x, result, kind
        return result

    def objective(self, x: Sequence[float]) -> float:
        residuals = self.evaluate("objective",x)
        try:
            value = math.fsum(v*v for v in residuals)
        except (OverflowError,ValueError) as exc:
            raise IntrinsicNumericalError("s1-intrinsic-objective-arithmetic:"+str(exc)) from exc
        if not math.isfinite(value):
            raise IntrinsicNumericalError("s1-intrinsic-nonfinite-objective")
        return value

    def inequality(self, x: Sequence[float]) -> tuple[float, ...]:
        return self.evaluate("inequality",x)


class _BranchAborted(RuntimeError):
    def __init__(self, branch: IntrinsicBranch) -> None:
        self.branch = branch
        super().__init__(branch.reason)


class IntrinsicExecutionAborted(RuntimeError):
    def __init__(self, partial: IntrinsicResult) -> None:
        self.partial = partial
        super().__init__(partial.aborted_reason)


def _branch(problem: IntrinsicProblem, candidate: int, orientation: Literal[1, -1], unavailable: str | None) -> IntrinsicBranch:
    tracker = IntrinsicTracker(problem,candidate,orientation)
    branch = IntrinsicBranch(candidate,orientation,"numerical-failed","not-started",None,0,None,None,"",None,None,None,
                             None,(),(),None,None,None,None,0,0,0,None,None,None)

    def record(status: Literal["unsupported-face", "unavailable", "seed-refused", "numerical-failed", "coordinates-returned", "aborted"],
               reason: str) -> IntrinsicBranch:
        return replace(branch,status=status,reason=reason,objective_calls=tracker.objective_calls,
            inequality_calls=tracker.inequality_calls,last_x=tracker.last_x,last_values=tracker.last_values,last_kind=tracker.last_kind)

    if not problem.embeddings[candidate].bounded_faces_edge_fused:
        return record("unsupported-face","S0-face-incidence-not-qualified-for-placement")
    if unavailable is not None:
        return record("unavailable",unavailable)
    try:
        import numpy as np
        from scipy.optimize import minimize

        vector_counts(problem,candidate)
        seed = make_intrinsic_seed(problem,candidate,orientation)
        branch = replace(branch,seed=seed)
        initial = audit_intrinsic_points(problem,candidate,orientation,seed.points)
        branch = replace(branch,initial_audit=initial,external_audits=1)
        failures = set(initial.findings)-{"metric-violation","constraint-violation","separation-violation"}
        if failures:
            return record("seed-refused","scaffold-shape-gauge-domain:"+','.join(sorted(failures)))
        start = pack(problem,candidate,seed.points)
        branch = replace(branch,solver_calls=1)
        result = minimize(tracker.objective,np.asarray(start,dtype=np.float64),method="SLSQP",jac="2-point",
            bounds=variable_bounds(problem,candidate),constraints=({"type":"ineq","fun":tracker.inequality},),
            options={"maxiter":600,"ftol":1e-10,"finite_diff_rel_step":1e-6,"disp":False,"workers":1})
        branch = replace(branch,success=bool(result.success),solver_status=int(result.status),solver_message=str(result.message),
                         nfev=int(result.nfev),njev=int(result.njev),nit=int(result.nit))
        if result.x.shape != (len(start),) or not np.isfinite(result.x).all():
            raise IntrinsicNumericalError("s1-intrinsic-invalid-solver-return")
        returned = tuple(float(v) for v in result.x)
        raw = unpack(problem,candidate,returned)
        rounded = tuple((float(format(x,'.3f')),float(format(y,'.3f'))) for x,y in raw)
        branch = replace(branch,returned_x=returned,raw=raw,rounded=rounded)
        final = audit_intrinsic_points(problem,candidate,orientation,raw)
        branch = replace(branch,raw_audit=final,external_audits=2)
        final_rounded = audit_intrinsic_points(problem,candidate,orientation,rounded)
        branch = replace(branch,rounded_audit=final_rounded,external_audits=3)
        _, hard = numerical_vectors(problem,candidate,orientation,returned)
        branch = replace(branch,final_inequalities=hard)
        return record("coordinates-returned","independent-intrinsic-audits-required-not-source-approval")
    except SeedFailure as exc:
        branch = replace(branch,seed=exc.seed)
        return record("seed-refused",str(exc))
    except SeedAborted as exc:
        branch = replace(branch,seed=exc.seed)
        raise _BranchAborted(record("aborted",str(exc))) from exc
    except IntrinsicNumericalError as exc:
        return record("numerical-failed",str(exc))
    except (Exception, KeyboardInterrupt) as exc:
        raise _BranchAborted(record("aborted",type(exc).__name__+":"+str(exc))) from exc


def run_intrinsic(problem: IntrinsicProblem, directory: Path) -> IntrinsicResult:
    """Private mechanism, not a scientific control driver. Caller owns authorization.

    Requires a NEW evidence directory; never adopts/resumes a failed reservation.
    Unit tests use pytest-owned roots. Scientific callers additionally need the
    separately approved project-owned sealed execution snapshot (not provided here).
    """
    if type(problem) is not IntrinsicProblem:
        raise ValueError("s1-typed-scalar-intrinsic-problem-required")
    problem.__post_init__()
    directory.mkdir(exist_ok=False)

    def write(name: str, value: object) -> None:
        data = record_bytes(value)
        from .research_decode import parse_research_json
        parse_research_json(data)
        stage = directory/('.stage-'+name)
        with stage.open('xb') as stream:
            stream.write(data)
            stream.flush()
            os.fsync(stream.fileno())
        os.link(stage,directory/name)
        stage.unlink()
        fd = os.open(directory,os.O_RDONLY)
        try:
            os.fsync(fd)
        finally:
            os.close(fd)

    write('input.json',problem)
    branches: list[IntrinsicBranch] = []
    environment: tuple[tuple[str,str], ...] = ()
    try:
        environment, unavailable = intrinsic_environment()
        write('environment.json',environment)
        for i in range(len(problem.embeddings)):
            for orientation in (1,-1):
                value = _branch(problem,i,orientation,unavailable)
                write(f'branch-{len(branches):02d}.json',value)
                branches.append(value)
    except (Exception, KeyboardInterrupt) as exc:
        if isinstance(exc,_BranchAborted):
            branches.append(exc.branch)
        partial = IntrinsicResult(problem,environment,tuple(branches),type(exc).__name__+":"+str(exc))
        write('aborted.json',partial)
        raise IntrinsicExecutionAborted(partial) from exc
    complete = IntrinsicResult(problem,environment,tuple(branches))
    write('complete.json',complete)
    members = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(directory.iterdir()) if p.is_file()}
    write('manifest.json',{"kind":"private-S1-intrinsic-not-source-geometry", "members":members})
    return complete


def read_intrinsic(problem: IntrinsicProblem, directory: Path) -> IntrinsicResult:
    """Committed evidence only. Rebind source/scalar authority externally first."""
    from .cycle_s1_intrinsic_audit import audit_intrinsic_result
    from .research_decode import MAX_BYTES, decode_research_record, parse_research_json

    def payload(name: str) -> bytes:
        p = directory/name
        if p.is_symlink() or not p.is_file() or p.stat().st_size > MAX_BYTES:
            raise ValueError("s1-intrinsic-bounded-owned-evidence-file")
        return p.read_bytes()

    manifest = parse_research_json(payload('manifest.json'))
    if type(manifest) is not dict or set(manifest) != {"kind","members"} or manifest['kind'] != "private-S1-intrinsic-not-source-geometry":
        raise ValueError("s1-intrinsic-completion-index-kind")
    members = manifest['members']
    names = {"input.json","environment.json","complete.json"} | {f'branch-{i:02d}.json' for i in range(2*len(problem.embeddings))}
    if type(members) is not dict or set(members) != names:
        raise ValueError("s1-intrinsic-completion-members")
    data = {name: payload(name) for name in names}
    if any(hashlib.sha256(data[name]).hexdigest() != members[name] for name in names):
        raise ValueError("s1-intrinsic-completion-hash")
    if data['input.json'] != record_bytes(problem):
        raise ValueError("s1-intrinsic-original-scalar-input-binding")
    result = decode_research_record(data['complete.json'],IntrinsicResult)
    if result.aborted_reason is not None or data['environment.json'] != record_bytes(result.environment):
        raise ValueError("s1-intrinsic-complete-environment-or-status")
    for i, branch in enumerate(result.branches):
        if data[f'branch-{i:02d}.json'] != record_bytes(branch):
            raise ValueError("s1-intrinsic-branch-payload-binding")
    audit_intrinsic_result(problem,result)
    return result
