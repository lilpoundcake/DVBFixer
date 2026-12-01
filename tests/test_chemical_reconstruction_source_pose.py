import hashlib
import json
from dataclasses import replace

import numpy as np
import pytest

from dvbfixer.chemical_reconstruction.cycle_ft1_readback import read_ft1_unit
from dvbfixer.chemical_reconstruction.cycle_s1_admission import compile_s1_admission
from dvbfixer.chemical_reconstruction.cycle_source_intrinsic import (
    PlacementSource,
    read_source_intrinsic,
    run_source_intrinsic,
)
from dvbfixer.chemical_reconstruction.cycle_source_placement import (
    replay_source_seeds,
    run_source_placement,
)
from dvbfixer.chemical_reconstruction.cycle_source_placement_readback import (
    _verified_objective,
    read_source_placement,
)
from dvbfixer.chemical_reconstruction.cycle_source_pose import SourcePose
from dvbfixer.chemical_reconstruction.cycle_source_vectors import SourceVectors, placement_objective
from dvbfixer.chemical_reconstruction.cycle_topology_plan import compile_cycle_topology_plan
from tests.test_chemical_reconstruction_cycle_audit import source_fixture


def test_saved_trp_objective_uses_writer_arithmetic():
    # Actual retained residual where plain multiplication rounded one ULP higher.
    r = 0.259311566608595
    expected = float(r)**2
    assert placement_objective(np.array([r])) == placement_objective([r]) == expected
    row = json.loads(json.dumps(dict(residual=[r], objective=expected)))
    assert _verified_objective(row) == expected
    with pytest.raises(ValueError, match="readback:objective"):
        _verified_objective(dict(row, objective=float(np.nextafter(expected, np.inf))))


def build_source(parent, mask):
    problem, prepared, metadata, _ = source_fixture(parent, mask.split())
    topology = compile_cycle_topology_plan(problem)
    return PlacementSource(problem, prepared, metadata, topology, compile_s1_admission(problem, topology))


@pytest.fixture
def source():
    return build_source("TYR", "CB CG CD1 CD2 CE1 CE2 CZ OH")


def test_source_profile_and_all_flexible_islands(source, tmp_path):
    directory = tmp_path/"intrinsic"
    records = run_source_intrinsic(source, directory)
    assert read_source_intrinsic(source, directory) == records
    with pytest.raises(ValueError):
        read_ft1_unit(source.authenticated_scalars(), directory, exact_contact=True)
    for record in records:
        for label in range(8):
            pose = SourcePose(source.problem.source, source.admission, record.solver, label)
            assert [a.name for a in pose.flex] == ["CB", "OH"]
            x = pose.start.copy()
            x[-3] += .2
            assert np.array_equal(pose.local(x)[:-1], pose.local(pose.start)[:-1])
            residual, hard, constants = pose.vectors(SourceVectors(pose.context), x)
            coverage = source.admission.context.coverage
            assert len(residual) == sum(t.residual_count for t in coverage)
            assert len(hard)+len(constants) == sum(t.inequality_count for t in coverage)+48
            assert {o.identity for o in pose.additions(x)} == set(source.admission.context.generated)


def test_changed_prepared_bytes_refused_before_output(source, tmp_path):
    with pytest.raises(ValueError):
        run_source_intrinsic(replace(source, prepared=source.prepared+b"\n"), tmp_path/"intrinsic")
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize(("parent_name", "mask", "count"), [
    ("PHE", "CB CG CD1 CD2 CE1 CE2 CZ", 16),
    ("TYR", "CB CG CD1 CD2 CE1 CE2 CZ OH", 16),
    ("TRP", "CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2", 48),
])
def test_source_placement_control(parent_name, mask, count, tmp_path, monkeypatch):
    source = build_source(parent_name, mask)
    parent, output = tmp_path/"parent", tmp_path/"output"
    run_source_intrinsic(source, parent)
    selected = run_source_placement(source, parent, output)
    records = [json.loads(p.read_bytes()) for p in sorted(output.glob("placement-*.json"))]
    assert len(records) == count
    assert sum(r["status"] == "intrinsic-not-qualified" for r in records) == count-16
    for r in records:
        if "audits" in r:
            assert r["audits"]["rounded"]["eligible_pair_count"] == len(source.admission.context.separation_pairs)

    def forbidden(*args, **kwargs):
        pytest.fail("readback invoked a constructor")

    monkeypatch.setattr("dvbfixer.chemical_reconstruction.cycle_source_placement.minimize", forbidden)
    assert replay_source_seeds(source, parent, output) == 16
    monkeypatch.setattr(np.linalg, "solve", forbidden)
    monkeypatch.setattr(SourcePose, "__init__", forbidden)
    assert read_source_placement(source, parent, output) == selected
    path = next(p for p in sorted(output.glob("placement-*.json")) if "audits" in json.loads(p.read_bytes()))
    row = json.loads(path.read_bytes())
    row["rounded"][0]["position"][0] += .001
    path.write_text(json.dumps(row))
    manifest_path = output/"manifest.json"
    manifest = json.loads(manifest_path.read_bytes())
    manifest["members"][path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    manifest_path.write_text(json.dumps(manifest))
    with pytest.raises(ValueError):
        read_source_placement(source, parent, output)
