"""Initial geometry only: source-derived CB and in-plane TYR substituents."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation
from scripts.chemical_reconstruction_aromatic_comparison import REVIEW_PIN
from scripts.chemical_reconstruction_aromatic_diagnosis import ROOT, observations
from scripts.chemical_reconstruction_aromatic_inputs import COHORT_PIN, S0_PIN, pinned
from scripts.chemical_reconstruction_aromatic_ranking import DIAGNOSIS, historical_pool

from dvbfixer.chemical_reconstruction.contracts import ConstraintKind
from dvbfixer.chemical_reconstruction.cycle_audit import round_cycle_additions
from dvbfixer.chemical_reconstruction.cycle_contract import CycleConstructionProblem
from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.cycle_s1_contract import S1Admission
from dvbfixer.chemical_reconstruction.cycle_source import CycleSourceMetadata
from dvbfixer.chemical_reconstruction.cycle_source_intrinsic import (
    PlacementSource,
    read_source_intrinsic,
)
from dvbfixer.chemical_reconstruction.cycle_source_pose import SourcePose
from dvbfixer.chemical_reconstruction.cycle_source_pose_audit import audit_source_return
from dvbfixer.chemical_reconstruction.cycle_topology_plan import CycleTopologyPlan
from dvbfixer.chemical_reconstruction.measurement import torsion_degrees
from dvbfixer.chemical_reconstruction.research_decode import decode_research_record


def unit(v):
    length = np.linalg.norm(v)
    if not length > 1e-12:
        raise ValueError("degenerate seed frame")
    return v/length


def geometric_start(context, pose, label, parent="TYR", ring_degrees=0, *, observed_cg=None, chi1_offset=0,
                    trp_bend=None):
    target, = {a.component for a in context.generated}
    known = {o.identity.name: np.array(o.angstrom) for o in context.observations if o.identity.component == target}
    ca, n, c = (known[a] for a in ("CA", "N", "C"))
    metrics = {tuple(a.name for a in m.atoms): m.target for m in context.metrics}

    def metric(*names):
        return metrics[names] if names in metrics else metrics[names[::-1]]

    # Intersect two angular cones about the N and C directions in world axes.
    if "CB" in known:
        cb = known["CB"]
    else:
        axes = np.stack((unit(n-ca), unit(c-ca)))
        dot = np.cos(np.radians([metric("N","CA","CB"), metric("C","CA","CB")]))
        projection = axes.T @ np.linalg.solve(axes @ axes.T, dot)
        stereo, = (q for q in context.constraints if q.kind == ConstraintKind.STEREO_FRAME)
        if [a.name for a in stereo.atoms] != ["CA","N","C","CB"]:
            raise ValueError("unexpected stereo frame")
        side = math.sqrt(1-projection @ projection)*stereo.orientation*unit(np.cross(*axes))
        cb = ca + metric("CA","CB")*(projection+side)
    axis = unit(cb-ca)
    radial = unit((n-ca)-axis*((n-ca) @ axis))
    chi1 = (-60.,60.,180.,0.)[label % 4]
    if chi1_offset:
        if observed_cg is not None:
            raise ValueError("chi1 sampling requires generated CG")
        chi1 += chi1_offset
    theta = math.radians(metric("CA","CB","CG"))
    if trp_bend is not None:
        if parent!="TRP" or observed_cg is not None or "CG" in known:
            raise ValueError("TRP bend control requires a generated indole attachment")
        theta = math.radians(trp_bend)
    direction = -math.cos(theta)*axis + math.sin(theta)*Rotation.from_rotvec(math.radians(chi1)*axis).apply(radial)
    if observed_cg is None:
        cg = cb + metric("CB","CG")*direction
        measured = torsion_degrees((n,ca,cb,cg))
        if abs(math.remainder(measured-chi1, 360)) > 1e-8:
            raise ValueError("chi1 construction mismatch")
    else:
        if "CB" not in known:
            raise ValueError("fixed CG placement requires observed CB")
        cg = np.asarray(observed_cg)
    q = {a.name: point for a, point in zip(pose.ring, pose.q, strict=True)}

    def outward(atom, a, b):
        return -unit(unit(q[a]-q[atom])+unit(q[b]-q[atom]))

    u = outward("CG","CD1","CD2")
    normal = np.array([0.,0.,1.])
    if parent == "TRP":
        if set(q) != set("CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2".split()):
            raise ValueError("incomplete named fused TRP ring")
        # Positive displacement along this tangent decreases the CD1 angle.
        cd1 = unit(q["CD1"]-q["CG"])
        tangent = unit(cd1-u*(cd1 @ u))
        delta = math.radians(metric("CB","CG","CD2")-metric("CB","CG","CD1"))/2
        u = math.cos(delta)*u + math.sin(delta)*tangent
    elif parent not in {"PHE", "TYR"}:
        raise ValueError("unsupported aromatic initializer")
    v = unit(cb-cg)
    world_normal = unit(axis-v*(axis @ v))*(1 if label < 4 else -1)
    rotation = np.column_stack((v,np.cross(world_normal,v),world_normal)) @ np.stack((u,np.cross(normal,u),normal))
    if ring_degrees:
        rotation = Rotation.from_rotvec(-v * math.radians(ring_degrees)).as_matrix() @ rotation
    centre = cg-rotation @ q["CG"]
    flexible = {"CB":cb}
    if parent == "TYR":
        flexible["OH"] = centre+rotation @ (q["CZ"]+metric("CZ","OH")*outward("CZ","CE1","CE2"))
    w = Rotation.from_matrix(pose.rotation.T @ pose.frame.T @ rotation).as_rotvec()
    flex = np.array([flexible[a.name] for a in pose.flex]).reshape(-1, 3)
    return np.r_[(centre-pose.origin) @ pose.frame, w, ((flex-pose.origin) @ pose.frame).ravel()]


def source_cases():
    cohort, s0, review = ROOT/"cohort-02", ROOT/"topology-s0/controls-01", ROOT/"aromatic-placement-inputs-01"
    audited = json.loads(pinned(ROOT/"aromatic-comparison-01-readonly-diagnosis.json", DIAGNOSIS))
    members = json.loads(pinned(cohort/"complete.json", COHORT_PIN))["members"]
    reviewed = json.loads(pinned(review/"manifest.json", REVIEW_PIN))["members"]
    plans = {r["id"]: r.get("plan_digest") for r in json.loads(pinned(s0/"summary.json", S0_PIN))["controls"]}
    cases = [case for case in audited if case.startswith(("1TIM-TYR-", "1CRN-TYR-"))]
    assert len(cases) == 2
    for case in cases:
        def member(name, case=case):
            return pinned(cohort/case/name, members[case+"/"+name])

        problem = decode_research_record(member("r1/problem.json"), CycleConstructionProblem)
        metadata = decode_research_record(member("r1/metadata.json"), CycleSourceMetadata)
        topology = decode_research_record((s0/(case+".json")).read_bytes(), CycleTopologyPlan)
        if topology.digest != plans[case]:
            raise ValueError("source binding")
        name = case+".admission.json"
        admission = decode_research_record(pinned(review/name, reviewed[name]), S1Admission)
        source = PlacementSource(problem, member("prepared.pdb"), metadata, topology, admission)
        directory, manifest = historical_pool(case, audited[case])
        yield case, source, directory, manifest


def run(output):
    run = OwnedRun(output)
    for case, source, directory, manifest in source_cases():
        problem, admission = source.problem, source.admission
        branches = read_source_intrinsic(source, directory.parent/"intrinsic")
        for i, ev in enumerate(branches):
            for j in range(8):
                name = f"placement-{i:02}-{j}.json"
                row = json.loads(pinned(directory/name, manifest["members"][name]))
                pose = SourcePose(problem.source, admission, ev.solver, j)
                for arm in ("original", "geometric"):
                    if arm == "original":
                        x, raw = np.array(row["start"]), observations(row["start_additions"])
                    else:
                        x = geometric_start(admission.context, pose, j)
                        raw = pose.additions(x)
                    rounded = round_cycle_additions(raw)
                    audits, findings = audit_source_return(source, ev.solver, j, x, raw, rounded)
                    run.write(f"{case}-{i}-{j}-{arm}.json", dict(x=x.tolist(), raw=raw, rounded=rounded,
                              audits=audits, findings=findings))
    run.write("complete.json", dict(members=dict(run.members)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    run(**vars(parser.parse_args()))
