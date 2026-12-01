"""Private synthetic-only FT1 execution; no source placement or scientific runner."""
from __future__ import annotations

from dataclasses import replace
from pathlib import Path

from .cycle_ft1_audit import audit_ft1_plan
from .cycle_ft1_contract import FT1PlacedPoint
from .cycle_ft1_evidence import (
    CONTACT_KIND,
    CONTACT_PROFILE_SHA256,
    KIND,
    SOURCE_KIND,
    SOURCE_PROFILE_SHA256,
    FT1BranchEvidence,
    MajorIterations,
    OwnedRun,
    junctions,
    radius_diagnostics,
)
from .cycle_ft1_plan import compile_ft1_plan
from .cycle_ft1_seed import RadiusBudget, SeedJournal, _initialize_tree, initialize
from .cycle_s1_intrinsic import IntrinsicTracker, intrinsic_environment
from .cycle_s1_intrinsic_audit import audit_intrinsic_points
from .cycle_s1_intrinsic_contract import IntrinsicBranch, IntrinsicProblem
from .cycle_s1_intrinsic_geometry import (
    numerical_vectors,
    pack,
    unpack,
    variable_bounds,
    vector_counts,
)

METRIC_FINDINGS = {"metric-violation", "constraint-violation", "separation-violation"}


def _solve(tracker: IntrinsicTracker, trace: MajorIterations, start: tuple[float, ...],
           branch: IntrinsicBranch, *, exact_contact: bool = False) -> IntrinsicBranch:
    import numpy as np
    from scipy.optimize import minimize

    problem, candidate, sign = tracker.problem, branch.candidate, branch.orientation
    result = minimize(tracker.objective, np.asarray(start, dtype=np.float64), method="SLSQP",
                      jac="2-point", bounds=variable_bounds(problem, candidate),
                      constraints=({"type": "ineq", "fun": tracker.inequality},), callback=trace.callback,
                      options={"maxiter": 600, "ftol": 1e-10, "finite_diff_rel_step": 1e-6,
                               "disp": False, "workers": 1})
    if result.x.shape != (len(start),) or not np.isfinite(result.x).all():
        raise ValueError("ft1-invalid-solver-return")
    returned = tuple(float(v) for v in result.x)
    raw = unpack(problem, candidate, returned)
    rounded = tuple((float(format(x, ".3f")), float(format(y, ".3f"))) for x, y in raw)
    return replace(branch, status="coordinates-returned", reason="independent-intrinsic-audits",
                   success=bool(result.success), solver_status=int(result.status), solver_message=str(result.message),
                   nit=int(result.nit), nfev=int(result.nfev), njev=int(result.njev), returned_x=returned,
                   raw=raw, rounded=rounded, raw_audit=audit_intrinsic_points(problem, candidate, sign, raw, exact_contact=exact_contact),
                   rounded_audit=audit_intrinsic_points(problem, candidate, sign, rounded, exact_contact=exact_contact), external_audits=3,
                   final_inequalities=numerical_vectors(problem, candidate, sign, returned)[1],
                   objective_calls=tracker.objective_calls, inequality_calls=tracker.inequality_calls,
                   last_x=tracker.last_x, last_values=tracker.last_values, last_kind=tracker.last_kind)


def run_ft1_unit(problem: IntrinsicProblem, directory: Path, *, exact_contact: bool = False) -> tuple[FT1BranchEvidence, ...]:
    if type(problem) is not IntrinsicProblem or problem.origin_kind != "synthetic-geometric-scalars":
        raise ValueError("ft1-unit-requires-synthetic-scalar-authority")
    return _run_intrinsic(problem, directory, exact_contact=exact_contact)


def _run_intrinsic(problem: IntrinsicProblem, directory: Path, *, exact_contact: bool) -> tuple[FT1BranchEvidence, ...]:
    source = problem.origin_kind == "source-bound-scalars"
    if source and not exact_contact:
        raise ValueError("source intrinsic requires exact contact")
    plan = compile_ft1_plan(problem)
    audit_ft1_plan(problem, plan)
    run = OwnedRun(directory)
    run.write("input.json", problem)
    run.write("plan.json", plan)
    environment, unavailable = intrinsic_environment()
    run.write("runtime.json", {"environment": environment, "unavailable": unavailable})
    budget = RadiusBudget()
    results = []
    for index, label in enumerate(plan.labels):
        candidate, sign = label.candidate, label.orientation
        tree = plan.trees[candidate]
        journal = SeedJournal()
        budget.label = budget.face = 0
        tracker = IntrinsicTracker(problem, candidate, sign)
        name = f"iterations-{index:02}.ndjson"
        branch = IntrinsicBranch(candidate, sign, "unsupported-face", tree.reason, None, 0, None, None, "",
                                 None, None, None, None, (), (), None, None, None, None, 0, 0, 0, None, None, None)
        with (directory / name).open("xb") as stream:
            trace = MajorIterations(run, stream, tracker)
            try:
                if tree.status == "target-polygon-refused":
                    branch = replace(branch, status="seed-refused")
                elif tree.status == "tree-metadata-only":
                    if unavailable:
                        branch = replace(branch, status="unavailable", reason=unavailable)
                    else:
                        vector_counts(problem, candidate)
                        try:
                            constructor = _initialize_tree if source else initialize
                            constructor(problem, plan, candidate, sign, journal, budget)
                        except ValueError as exc:
                            if str(exc) != "minor-arc-face-family-unsupported":
                                raise
                            branch = replace(branch, status="seed-refused", reason=str(exc))
                        if journal.gauged:
                            initial = audit_intrinsic_points(problem, candidate, sign, journal.gauged, exact_contact=exact_contact)
                            branch = replace(branch, initial_audit=initial, external_audits=1)
                            if set(initial.findings) - METRIC_FINDINGS:
                                branch = replace(branch, status="seed-refused", reason="ft1-global-shape-gauge-domain")
                            else:
                                branch = replace(branch, solver_calls=1)
                                branch = _solve(tracker, trace, pack(problem, candidate, journal.gauged), branch, exact_contact=exact_contact)
                shared = tuple(edge.edge for edge in tree.dual)
                evidence = FT1BranchEvidence(journal.records(plan, candidate, sign), tuple(journal.local_faces),
                    tuple(FT1PlacedPoint(n, journal.placed[n]) for n in sorted(journal.placed)), journal.gauged,
                    branch, budget.label, trace.calls, radius_diagnostics(tuple(journal.radii)),
                    junctions(problem, journal.gauged, shared),
                    junctions(problem, branch.raw, shared))
                run.write(f"branch-{index:02}.json", evidence)
                run.members[name] = trace.digest.hexdigest()
                results.append(evidence)
            except (Exception, KeyboardInterrupt) as exc:
                run.write("aborted.json", dict(label=label, reason=f"{type(exc).__name__}:{exc}", solver=branch,
                    radius_budget=budget, journal=journal, iteration_attempts=trace.calls,
                    objective_calls=tracker.objective_calls, inequality_calls=tracker.inequality_calls,
                    last_x=tracker.last_x, last_values=tracker.last_values, last_kind=tracker.last_kind))
                raise
    manifest = dict(kind=CONTACT_KIND if exact_contact else KIND, plan_digest=plan.digest, members=dict(run.members),
                    checkpoints=[r.checkpoints for r in results], radius_calls=budget.plan)
    from .cycle_ft1_readback import verify_members
    if exact_contact:
        manifest["profile_sha256"] = CONTACT_PROFILE_SHA256
    if source:
        manifest.update(kind=SOURCE_KIND, profile_sha256=SOURCE_PROFILE_SHA256)
    verify_members(problem, directory, manifest, exact_contact=exact_contact, source=source)
    run.write("manifest.json", manifest)
    return tuple(results)
