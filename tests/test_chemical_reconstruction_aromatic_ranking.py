import json

import numpy as np
from scripts.chemical_reconstruction_aromatic_ranking import rank_pool
from scripts.chemical_reconstruction_tyr_seed_control import geometric_start

from dvbfixer.chemical_reconstruction.cycle_audit import round_cycle_additions
from dvbfixer.chemical_reconstruction.cycle_source_intrinsic import run_source_intrinsic
from dvbfixer.chemical_reconstruction.cycle_source_placement import run_source_placement
from dvbfixer.chemical_reconstruction.cycle_source_pose import SourcePose
from dvbfixer.chemical_reconstruction.cycle_source_pose_audit import audit_source_return
from tests.test_chemical_reconstruction_source_pose import build_source


def test_fixed_pool_and_tyr_seed_control(tmp_path):
    source = build_source("TYR", "CB CG CD1 CD2 CE1 CE2 CZ OH")
    parent, output = tmp_path/"intrinsic", tmp_path/"placement"
    records = run_source_intrinsic(source, parent)
    run_source_placement(source, parent, output)
    manifest = json.loads((output/"manifest.json").read_bytes())
    decision = rank_pool(source.problem.source, output, manifest)
    scores = decision["candidates"]
    assert scores and scores[decision["ranked"]]["total"] == min(s["total"] for s in scores.values())
    for record in records:
        for label in range(8):
            pose = SourcePose(source.problem.source, source.admission, record.solver, label)
            x = geometric_start(source.admission.context, pose, label)
            assert np.isfinite(x).all()
            raw = pose.additions(x)
            audits, findings = audit_source_return(source, record.solver, label, x, raw, round_cycle_additions(raw))
            assert not set(findings)-{"raw-geometry", "rounded-geometry"}
            for audit in audits.values():
                assert audit.global_l_status == "passed"
                assert all(t.passed for t in audit.terms if t.kind in {"planarity", "stereo-center-frame"})
