"""Internal fail-closed orchestration and atomic diffusion bundle publication."""

from __future__ import annotations

import ctypes
import errno
import hashlib
import json
import os
import shutil
import stat
import sys
import tempfile
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, replace
from pathlib import Path

from dvbfixer.ffutils.dat import AddedAtom, DatRecord, ResidueSummary
from dvbfixer.job_progress import emit_job_progress
from dvbfixer.model.diffusion.contract import (
    MAX_TRACE_BYTES,
    ArtifactReference,
    AtomIdentity,
    DiffusionCandidate,
    DiffusionContractError,
    DiffusionRequest,
    DiffusionResult,
    DiffusionStatus,
    ResidueIdentity,
    SamplerTrace,
    ValidationSummary,
)
from dvbfixer.model.diffusion.provenance import (
    PublicationArtifact,
    build_provenance_manifest,
)
from dvbfixer.model.diffusion.runner import (
    RunnerLimits,
    run_diffusion_runner,
)
from dvbfixer.model.diffusion.scope import (
    DiffusionScopeError,
    ScopeAdmission,
    assess_diffusion_scope,
)
from dvbfixer.model.diffusion.trace import validate_sampler_trace_context
from dvbfixer.model.diffusion.validate import (
    CandidateValidation,
    ValidationThresholds,
    build_validated_result,
)
from dvbfixer.timings import stage

BUNDLE_INDEX_SCHEMA_VERSION = 2
_RENAME_NOREPLACE = 1
_RENAME_EXCL = 4
_AT_FDCWD = -100


class DiffusionPipelineError(RuntimeError):
    """Raised when internal orchestration or publication fails closed."""


class _AtomicRenameUnavailable(DiffusionPipelineError):
    """The platform/filesystem needs the exclusive manifest-last commit route."""


@dataclass(frozen=True, slots=True)
class DiffusionPipelineOutcome:
    result: DiffusionResult | None
    admission: ScopeAdmission | None
    published_bundle: Path | None
    message: str = ""
    seed_outcomes_reported: bool = False

    @property
    def status(self) -> DiffusionStatus:
        if self.admission is not None and not self.admission.supported:
            return DiffusionStatus.UNSUPPORTED
        if self.result is None:
            return DiffusionStatus.FAILED
        return self.result.status


@stage("diffusion.pipeline")
def run_diffusion_pipeline(
    request: DiffusionRequest,
    command: Sequence[str | os.PathLike[str]],
    *,
    source_root: Path,
    work_parent: Path,
    destination_bundle: Path,
    limits: RunnerLimits | None = None,
    environment: Mapping[str, str] | None = None,
    thresholds: ValidationThresholds | None = None,
    repository_root: Path | None = None,
) -> DiffusionPipelineOutcome:
    """Run one request and publish validated or explicitly rejected candidates."""
    emit_job_progress("preparation")
    source_bytes = _read_source_artifact(
        source_root,
        request.normalized_pdb,
        max_bytes=(limits or RunnerLimits()).max_artifact_bytes,
    )
    from dvbfixer.model.diffusion.input_preparation import (
        EVIDENCE_FILES,
        audit_prepared_input,
        preparation_options,
    )

    preparation_artifacts = None
    try:
        options = preparation_options(request)
        if options is not None:
            original = _read_source_artifact(source_root, ArtifactReference(EVIDENCE_FILES["original"], options["original_sha256"]),
                                             max_bytes=(limits or RunnerLimits()).max_artifact_bytes)
            report_bytes = _read_source_artifact(source_root, ArtifactReference(EVIDENCE_FILES["report"], options["report_sha256"]),
                                                 max_bytes=10_000_000)
            audit_prepared_input(request, original, source_bytes, json.loads(report_bytes))
            preparation_artifacts = {"input-original": original, "input-prepared": source_bytes,
                                     "input-repair-report": report_bytes, "input-repair-request": request.to_json().encode()}
    except (ValueError, KeyError, TypeError, OSError) as exc:
        raise DiffusionPipelineError(f"invalid input preparation evidence: {exc}") from exc
    try:
        admission = assess_diffusion_scope(request, source_bytes)
    except DiffusionScopeError as exc:
        raise DiffusionPipelineError(str(exc)) from exc
    for warning in admission.warnings:
        print(f"WARNING: {warning}", flush=True)
    if not admission.supported:
        return DiffusionPipelineOutcome(
            result=None,
            admission=admission,
            published_bundle=None,
            message=admission.message,
        )

    work_parent = _require_directory(work_parent, "work_parent")
    from dvbfixer.model.diffusion.input_geometry import (
        InputGeometryError,
        require_input_geometry,
    )

    try:
        with stage("diffusion.input_geometry"):
            require_input_geometry(request, source_bytes, work_parent)
    except InputGeometryError as exc:
        raise DiffusionPipelineError(str(exc)) from exc
    workspace = Path(
        tempfile.mkdtemp(
            prefix=".dvbfixer-diffusion-run.",
            dir=work_parent,
        )
    )
    shutil.rmtree(workspace)
    diagnostics_warning = False
    try:
        emit_job_progress("runner")
        with stage("diffusion.runner"):
            runner_result = run_diffusion_runner(
                request,
                command,
                source_root=source_root,
                workspace=workspace,
                limits=limits,
                environment=environment,
            )
        emit_job_progress("validation")
        validations: list[CandidateValidation] = []
        with stage("diffusion.validation"):
            result = build_validated_result(
                request,
                runner_result,
                workspace=workspace,
                thresholds=thresholds,
                on_validated=validations.extend,
            )
        # SUCCESS means at least one candidate passed, not that every requested
        # seed survived sampling/refinement/validation. Keep the private runner
        # evidence for omitted seeds even when the accepted subset publishes.
        published_seeds = {candidate.seed for candidate in result.candidates}
        missing_seeds = sorted(set(request.seeds) - published_seeds)
        diagnostics_warning = result.status is not DiffusionStatus.SUCCESS or bool(missing_seeds)
        if missing_seeds:
            print(f"WARNING: Diffusion seeds absent from publication: {missing_seeds}; "
                  "retaining private runner evidence", flush=True)
        if result.status not in {DiffusionStatus.SUCCESS, DiffusionStatus.FAILED}:
            return DiffusionPipelineOutcome(
                result=result,
                admission=admission,
                published_bundle=None,
                message=result.message,
            )
        if not result.candidates:
            return DiffusionPipelineOutcome(
                result=result,
                admission=admission,
                published_bundle=None,
                message=result.message,
            )
        emit_job_progress("publication")
        publish_diffusion_bundle(
            request,
            result,
            workspace=workspace,
            destination_bundle=destination_bundle,
            repository_root=repository_root,
            input_preparation_artifacts=preparation_artifacts,
            seed_validations=validations,
        )
        from dvbfixer.model.diffusion.seed_outcomes import SEED_OUTCOMES_FILE, seed_outcome_lines

        report_path = destination_bundle / SEED_OUTCOMES_FILE
        seed_outcomes_reported = False
        if report_path.is_file():
            for line in seed_outcome_lines(json.loads(report_path.read_bytes()), str(destination_bundle)):
                print(line, flush=True)
            seed_outcomes_reported = True
        return DiffusionPipelineOutcome(
            result=result,
            admission=admission,
            published_bundle=destination_bundle,
            message=result.message,
            seed_outcomes_reported=seed_outcomes_reported,
        )
    except BaseException:
        # Cancellation/interrupts must retain raw and completed-stage evidence
        # too. This is cleanup bookkeeping only; the original exit propagates.
        diagnostics_warning = True
        raise
    finally:
        if workspace.is_dir():
            # Even complete success must retain raw arrays/per-gap traces. The
            # publication is a validated selection, not the entire run record.
            level = "WARNING" if diagnostics_warning else "INFO"
            print(f"{level}: Retained private diffusion diagnostics: {workspace}", flush=True)


@stage("diffusion.publication")
def publish_diffusion_bundle(
    request: DiffusionRequest,
    result: DiffusionResult,
    *,
    workspace: Path,
    destination_bundle: Path,
    repository_root: Path | None = None,
    before_commit: Callable[[Path], None] | None = None,
    input_preparation_artifacts: Mapping[str, bytes] | None = None,
    seed_validations: Sequence[CandidateValidation] | None = None,
) -> Path:
    """Publish accepted or explicitly validation-failed candidates atomically."""
    if result.status not in {DiffusionStatus.SUCCESS, DiffusionStatus.FAILED}:
        raise DiffusionPipelineError("unsupported diffusion result cannot be published")
    if len(result.candidates) != len(result.validation_summaries):
        raise DiffusionPipelineError("candidate and validation counts do not match")
    from dvbfixer.model.diffusion.input_preparation import (
        audit_preparation_payloads,
        preparation_options,
    )

    if (preparation_options(request) is not None) != (input_preparation_artifacts is not None):
        raise DiffusionPipelineError("input repair evidence must accompany a prepared request")
    if input_preparation_artifacts is not None:
        audit_preparation_payloads(request, input_preparation_artifacts)

    root = _require_directory(workspace, "validation workspace")
    destination = destination_bundle.expanduser().absolute()
    parent = _require_directory(destination.parent, "publication parent")
    if destination.exists() or destination.is_symlink():
        raise DiffusionPipelineError("diffusion destination bundle already exists")

    staging = Path(
        tempfile.mkdtemp(
            prefix=f".{destination.name}.",
            suffix=".tmp",
            dir=parent,
        )
    )
    committed = False
    try:
        bundle_candidates: list[dict[str, object]] = []
        for candidate, summary in zip(
            result.candidates,
            result.validation_summaries,
        ):
            bundle_candidates.append(
                _stage_candidate(
                    request,
                    candidate,
                    summary,
                    result,
                    workspace=root,
                    staging=staging,
                    repository_root=repository_root,
                    input_preparation_artifacts=input_preparation_artifacts,
                )
            )
        outcome_index: dict[str, object] = {}
        if seed_validations is not None:
            from dataclasses import asdict

            from dvbfixer.model.diffusion.seed_outcomes import stage_seed_outcomes

            def write_outcome_artifact(name: str, data: bytes) -> None:
                target = staging / name
                target.parent.mkdir(parents=True, exist_ok=True)
                _write_file_fsync(target, data)
                _fsync_directory(target.parent)

            try:
                reference = stage_seed_outcomes(request, result, seed_validations,
                    read_coordinates=lambda reference: _read_workspace_artifact(root, reference),
                    write_artifact=write_outcome_artifact)
            except ValueError as exc:
                raise DiffusionPipelineError(f"invalid seed outcome report: {exc}") from exc
            outcome_index["seed_outcomes"] = asdict(reference)
        index_path = staging / "bundle.json"
        _write_file_fsync(
            index_path,
            (
                json.dumps(
                    {
                        "schema_version": BUNDLE_INDEX_SCHEMA_VERSION,
                        "status": (
                            "success"
                            if result.status is DiffusionStatus.SUCCESS
                            else "validation_failed"
                        ),
                        "message": result.message,
                        "requested_profile": next(
                            (
                                option.value
                                for option in request.backend_options
                                if option.name == "profile"
                            ),
                            None,
                        ),
                        "candidates": bundle_candidates,
                        **outcome_index,
                    },
                    ensure_ascii=False,
                    sort_keys=True,
                    indent=2,
                )
                + "\n"
            ).encode("utf-8"),
        )
        _fsync_directory(staging)
        if before_commit is not None:
            before_commit(staging)
        _rename_bundle(staging, destination)
        committed = True
        _fsync_directory(parent)
    except BaseException:
        shutil.rmtree(staging, ignore_errors=True)
        if committed:
            shutil.rmtree(destination, ignore_errors=True)
            try:
                _fsync_directory(parent)
            except OSError:
                pass
        raise
    return destination


def _stage_candidate(
    request: DiffusionRequest,
    candidate: DiffusionCandidate,
    summary: ValidationSummary,
    result: DiffusionResult,
    *,
    workspace: Path,
    staging: Path,
    repository_root: Path | None,
    input_preparation_artifacts: Mapping[str, bytes] | None = None,
) -> dict[str, object]:
    candidate_bytes = _read_workspace_artifact(
        workspace,
        candidate.coordinate_artifact,
    )
    trace_bytes = _read_contained_artifact(
        workspace,
        candidate.sampler_trace_artifact,
        max_bytes=MAX_TRACE_BYTES,
    )
    try:
        trace = SamplerTrace.from_json(trace_bytes.decode("utf-8"))
        validate_sampler_trace_context(
            trace,
            request,
            result.backend_provenance,
        )
    except (DiffusionContractError, UnicodeDecodeError) as exc:
        raise DiffusionPipelineError(
            f"candidate {candidate.candidate_id!r} has invalid sampler trace: {exc}"
        ) from exc
    stem = _safe_stem(candidate.candidate_id)
    pdb_name = f"{stem}.pdb"
    dat_name = f"{stem}.dat"
    provenance_name = f"{stem}.diffusion.json"
    trace_name = f"{stem}.sampler-trace.json"

    from dvbfixer.model.diffusion.refinement_evidence import (
        MAX_REFINEMENT_EVIDENCE_BYTES,
        MAX_REFINEMENT_REPORT_BYTES,
        StagedRefinementEvidence,
        bind_evidence,
        evidence_reference,
    )

    extra_artifacts = []
    if input_preparation_artifacts is not None:
        for role, data in input_preparation_artifacts.items():
            suffix = "pdb" if role in {"input-original", "input-prepared"} else "json"
            name = f"{stem}.{role}.{suffix}"
            _write_file_fsync(staging / name, data)
            extra_artifacts.append(PublicationArtifact(role, name, _sha256_bytes(data)))
    reference = evidence_reference(trace)
    if reference is not None:
        evidence = StagedRefinementEvidence.from_json(_read_contained_artifact(
            workspace, reference, max_bytes=MAX_REFINEMENT_EVIDENCE_BYTES).decode("utf-8"))
        evidence.validate_request(request, seed=candidate.seed)
        if evidence.selected != candidate.coordinate_artifact:
            raise DiffusionPipelineError("staged evidence does not select the published candidate")

        def stage_coordinate(artifact, role, suffix="pdb"):
            if artifact is None:
                return None
            data = _read_contained_artifact(workspace, artifact,
                max_bytes=MAX_REFINEMENT_REPORT_BYTES if suffix == "json" else 1_000_000_000)
            name = f"{stem}.{role}.{suffix}"
            _write_file_fsync(staging / name, data)
            extra_artifacts.append(PublicationArtifact(role, name, _sha256_bytes(data)))
            return ArtifactReference(name, _sha256_bytes(data))

        evidence = replace(evidence, raw=stage_coordinate(evidence.raw, "raw"),
            stage1=stage_coordinate(evidence.stage1, "stage1"),
            report=stage_coordinate(evidence.report, "refinement-report", "json"),
            selected=ArtifactReference(pdb_name, _sha256_bytes(candidate_bytes)),
            request_sha256=_sha256_bytes(request.to_json().encode("utf-8")))
        name = f"{stem}.refinement-evidence.json"
        data = evidence.to_json().encode("utf-8")
        _write_file_fsync(staging / name, data)
        reference = ArtifactReference(name, _sha256_bytes(data))
        extra_artifacts.append(PublicationArtifact("refinement-evidence", name, reference.sha256))
        trace = bind_evidence(trace, reference)
        trace_bytes = trace.to_json().encode("utf-8")

    pdb_path = staging / pdb_name
    _write_file_fsync(pdb_path, candidate_bytes)
    dat_record = _candidate_dat_record(
        candidate_bytes,
        set(candidate.generated_residues),
    )
    dat_bytes = (
        json.dumps(
            dat_record.to_dict(),
            ensure_ascii=False,
            sort_keys=True,
            indent=2,
        )
        + "\n"
    ).encode("utf-8")
    dat_path = staging / dat_name
    _write_file_fsync(dat_path, dat_bytes)
    trace_path = staging / trace_name
    _write_file_fsync(trace_path, trace_bytes)

    artifacts = (
        PublicationArtifact("pdb", pdb_name, _sha256_bytes(candidate_bytes)),
        PublicationArtifact("dat", dat_name, _sha256_bytes(dat_bytes)),
        PublicationArtifact("sampler-trace", trace_name, _sha256_bytes(trace_bytes)),
        *extra_artifacts,
    )
    published_candidate = replace(
        candidate,
        coordinate_artifact=ArtifactReference(pdb_name, artifacts[0].sha256),
        sampler_trace_artifact=ArtifactReference(trace_name, artifacts[2].sha256),
    )
    manifest = build_provenance_manifest(
        request,
        published_candidate,
        summary,
        result.backend_provenance,
        result.runner_diagnostics,
        artifacts,
        resource_metrics=result.resource_metrics,
        repository_root=repository_root,
    )
    manifest_bytes = manifest.to_json().encode("utf-8")
    manifest_path = staging / provenance_name
    _write_file_fsync(manifest_path, manifest_bytes)
    return {
        "candidate_id": candidate.candidate_id,
        "seed": candidate.seed,
        "validation_passed": summary.passed,
        "hard_gate_failures": list(summary.hard_gate_failures),
        "pdb": {
            "path": pdb_name,
            "sha256": artifacts[0].sha256,
        },
        "dat": {
            "path": dat_name,
            "sha256": artifacts[1].sha256,
        },
        "sampler_trace": {
            "path": trace_name,
            "sha256": artifacts[2].sha256,
        },
        "provenance": {
            "path": provenance_name,
            "sha256": _sha256_bytes(manifest_bytes),
        },
    }


def _candidate_dat_record(
    candidate_bytes: bytes,
    generated_residues: set[ResidueIdentity],
) -> DatRecord:
    try:
        text = candidate_bytes.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise DiffusionPipelineError("candidate PDB is not valid UTF-8") from exc

    added_atoms: list[AddedAtom] = []
    residue_summary: dict[str, ResidueSummary] = {}
    seen: set[AtomIdentity] = set()
    for line_number, line in enumerate(text.splitlines(), 1):
        if line[:6].strip() not in {"ATOM", "HETATM"}:
            continue
        if len(line) < 54:
            raise DiffusionPipelineError(
                f"candidate PDB has a truncated coordinate on line {line_number}"
            )
        identity = AtomIdentity(
            line[21],
            line[22:26].strip(),
            line[26].strip(),
            line[12:16].strip(),
        )
        residue = ResidueIdentity(
            identity.chain,
            identity.residue_number,
            identity.insertion_code,
        )
        if residue not in generated_residues:
            continue
        if identity in seen:
            raise DiffusionPipelineError("candidate PDB has duplicate generated atom identity")
        seen.add(identity)
        resname = line[17:20].strip()
        element = line[76:78].strip() if len(line) >= 78 else ""
        if not element:
            element = next(
                (
                    character
                    for character in identity.atom_name
                    if character.isalpha()
                ),
                "",
            )
        element = element.upper()
        added_atoms.append(
            {
                "chain": identity.chain,
                "resid": identity.residue_number,
                "icode": identity.insertion_code,
                "resname": resname,
                "atom": identity.atom_name,
                "element": element,
            }
        )
        key = (
            f"{identity.chain}/{resname}"
            f"{identity.residue_number}{identity.insertion_code}"
        )
        bucket = residue_summary.setdefault(
            key,
            {"heavy": 0, "hydrogen": 0},
        )
        if element == "H":
            bucket["hydrogen"] += 1
        else:
            bucket["heavy"] += 1

    represented = {
        ResidueIdentity(atom["chain"], atom["resid"], atom["icode"])
        for atom in added_atoms
    }
    if represented != generated_residues:
        raise DiffusionPipelineError(
            "candidate PDB does not represent every generated residue in DatRecord"
        )
    return DatRecord(
        description=(
            "Diffusion gap-reconstruction data. Every atom in a generated "
            "residue is recorded as added."
        ),
        added_atoms=added_atoms,
        residue_summary=residue_summary,
    )


def _read_source_artifact(
    root: Path,
    artifact: ArtifactReference,
    *,
    max_bytes: int,
) -> bytes:
    source_root = _require_directory(root, "source_root")
    return _read_contained_artifact(
        source_root,
        artifact,
        max_bytes=max_bytes,
    )


def _read_workspace_artifact(
    workspace: Path,
    artifact: ArtifactReference,
) -> bytes:
    return _read_contained_artifact(
        workspace,
        artifact,
        max_bytes=None,
    )


def _read_contained_artifact(
    root: Path,
    artifact: ArtifactReference,
    *,
    max_bytes: int | None,
) -> bytes:
    path = root.joinpath(*Path(artifact.path).parts)
    current = root
    for part in Path(artifact.path).parts:
        current = current / part
        if current.is_symlink():
            raise DiffusionPipelineError(
                f"artifact path contains a symlink: {artifact.path}"
            )
    try:
        resolved = path.resolve(strict=True)
    except FileNotFoundError as exc:
        raise DiffusionPipelineError(
            f"artifact does not exist: {artifact.path}"
        ) from exc
    if not resolved.is_relative_to(root):
        raise DiffusionPipelineError(
            f"artifact escapes its workspace: {artifact.path}"
        )
    flags = os.O_RDONLY
    if hasattr(os, "O_CLOEXEC"):
        flags |= os.O_CLOEXEC
    if hasattr(os, "O_NOFOLLOW"):
        flags |= os.O_NOFOLLOW
    try:
        descriptor = os.open(path, flags)
    except OSError as exc:
        raise DiffusionPipelineError(
            f"artifact could not be opened safely: {artifact.path}"
        ) from exc
    try:
        file_stat = os.fstat(descriptor)
        if not stat.S_ISREG(file_stat.st_mode) or file_stat.st_nlink != 1:
            raise DiffusionPipelineError(
                f"artifact is not a private regular file: {artifact.path}"
            )
        if max_bytes is not None and file_stat.st_size > max_bytes:
            raise DiffusionPipelineError(
                f"artifact exceeds the size limit: {artifact.path}"
            )
        data = bytearray()
        digest = hashlib.sha256()
        while chunk := os.read(descriptor, 1024 * 1024):
            data.extend(chunk)
            digest.update(chunk)
    finally:
        os.close(descriptor)
    if digest.hexdigest() != artifact.sha256.lower():
        raise DiffusionPipelineError(
            f"artifact SHA-256 mismatch: {artifact.path}"
        )
    return bytes(data)


def _rename_bundle(staging: Path, destination: Path) -> None:
    if os.name != "posix":
        raise DiffusionPipelineError(
            "atomic no-replace bundle publication is unavailable on this platform"
        )
    try:
        if sys.platform == "darwin":
            _rename_bundle_macos(staging, destination)
        else:
            _rename_bundle_linux(staging, destination)
    except _AtomicRenameUnavailable:
        from dvbfixer.model.diffusion.bundle_commit import commit_manifest_last

        try:
            commit_manifest_last(staging, destination)
        except FileExistsError as exc:
            raise DiffusionPipelineError("diffusion destination bundle already exists") from exc


def _rename_bundle_linux(staging: Path, destination: Path) -> None:
    try:
        libc = ctypes.CDLL(None, use_errno=True)
        renameat2 = libc.renameat2
    except (AttributeError, OSError) as exc:
        raise _AtomicRenameUnavailable(
            "atomic no-replace bundle publication requires renameat2"
        ) from exc
    renameat2.argtypes = (
        ctypes.c_int,
        ctypes.c_char_p,
        ctypes.c_int,
        ctypes.c_char_p,
        ctypes.c_uint,
    )
    renameat2.restype = ctypes.c_int
    error_number = _call_rename(
        renameat2,
        (
            _AT_FDCWD,
            os.fsencode(staging),
            _AT_FDCWD,
            os.fsencode(destination),
            _RENAME_NOREPLACE,
        ),
    )
    _raise_rename_error(error_number, destination)


def _rename_bundle_macos(staging: Path, destination: Path) -> None:
    try:
        libc = ctypes.CDLL(None, use_errno=True)
        renamex_np = libc.renamex_np
    except (AttributeError, OSError) as exc:
        raise _AtomicRenameUnavailable(
            "atomic no-replace bundle publication requires renamex_np"
        ) from exc
    renamex_np.argtypes = (
        ctypes.c_char_p,
        ctypes.c_char_p,
        ctypes.c_uint,
    )
    renamex_np.restype = ctypes.c_int
    error_number = _call_rename(
        renamex_np,
        (
            os.fsencode(staging),
            os.fsencode(destination),
            _RENAME_EXCL,
        ),
    )
    _raise_rename_error(error_number, destination)


def _call_rename(function: object, arguments: tuple[object, ...]) -> int:
    ctypes.set_errno(0)
    result = function(*arguments)  # type: ignore[operator]
    return 0 if result == 0 else ctypes.get_errno()


def _raise_rename_error(error_number: int, destination: Path) -> None:
    if error_number == 0:
        return
    if error_number == errno.EEXIST:
        raise DiffusionPipelineError("diffusion destination bundle already exists")
    if error_number in {errno.ENOSYS, errno.EINVAL, errno.ENOTSUP}:
        raise _AtomicRenameUnavailable(
            "atomic no-replace bundle publication is unavailable on this filesystem"
        )
    raise OSError(
        error_number,
        os.strerror(error_number),
        os.fspath(destination),
    )


def _write_file_fsync(path: Path, data: bytes) -> None:
    flags = os.O_WRONLY | os.O_CREAT | os.O_EXCL
    descriptor = os.open(path, flags, 0o600)
    try:
        with os.fdopen(descriptor, "wb") as handle:
            handle.write(data)
            handle.flush()
            os.fsync(handle.fileno())
    except BaseException:
        path.unlink(missing_ok=True)
        raise


def _fsync_directory(path: Path) -> None:
    flags = os.O_RDONLY
    if hasattr(os, "O_DIRECTORY"):
        flags |= os.O_DIRECTORY
    descriptor = os.open(path, flags)
    try:
        os.fsync(descriptor)
    finally:
        os.close(descriptor)


def _safe_stem(candidate_id: str) -> str:
    if not candidate_id or candidate_id in {".", ".."}:
        raise DiffusionPipelineError("candidate ID is not a safe bundle stem")
    if any(character not in "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789._-" for character in candidate_id):
        raise DiffusionPipelineError("candidate ID is not a safe bundle stem")
    return candidate_id


def _require_directory(path: Path, field_name: str) -> Path:
    if path.is_symlink() or not path.is_dir():
        raise DiffusionPipelineError(
            f"{field_name} must be a regular directory, not a symlink"
        )
    return path.resolve(strict=True)


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()
