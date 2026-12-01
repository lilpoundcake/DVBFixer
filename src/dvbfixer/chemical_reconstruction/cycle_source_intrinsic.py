"""Source-authenticated FT1 entry points. Prepared bytes never enter the solver."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from .cycle_contract import CycleConstructionProblem
from .cycle_ft1_evidence import FT1BranchEvidence
from .cycle_ft1_readback import _payload, verify_members
from .cycle_ft1_unit import _run_intrinsic
from .cycle_s1_admission import audit_s1_admission
from .cycle_s1_contract import S1Admission
from .cycle_s1_intrinsic_contract import IntrinsicProblem, source_intrinsic_problem
from .cycle_source import CycleSourceMetadata, audit_cycle_source
from .cycle_topology_plan import CycleTopologyPlan
from .research_decode import MAX_BYTES, parse_research_json


@dataclass(frozen=True)
class PlacementSource:
    problem: CycleConstructionProblem
    prepared: bytes
    metadata: CycleSourceMetadata
    topology: CycleTopologyPlan
    admission: S1Admission

    def authenticated_scalars(self) -> IntrinsicProblem:
        audit_cycle_source(self.problem, self.prepared, self.metadata)
        audit_s1_admission(self.problem, self.topology, self.admission)
        if self.admission.intrinsic is None or self.admission.context is None:
            raise ValueError("source intrinsic requires admitted scalar and context views")
        return source_intrinsic_problem(self.admission.intrinsic)


def run_source_intrinsic(source: PlacementSource, directory: Path) -> tuple[FT1BranchEvidence, ...]:
    return _run_intrinsic(source.authenticated_scalars(), directory, exact_contact=True)


def read_source_intrinsic(source: PlacementSource, directory: Path) -> tuple[FT1BranchEvidence, ...]:
    scalars = source.authenticated_scalars()
    manifest = parse_research_json(_payload(directory/"manifest.json", MAX_BYTES))
    return verify_members(scalars, directory, manifest, exact_contact=True, source=True)
