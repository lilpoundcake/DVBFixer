import json
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.spatial.transform import Rotation
from scripts.chemical_reconstruction_chi1_bound import axial_bound
from scripts.chemical_reconstruction_indole_native_angles import ring_error_terms
from scripts.chemical_reconstruction_trp_donor import directed_contacts
from scripts.chemical_reconstruction_fixed_edge import fit_edge
from scripts.chemical_reconstruction_phenyl_naming import naming_choice
from scripts.chemical_reconstruction_phenyl_precision import guarded_sign
from scripts.chemical_reconstruction_pose_alternatives import choose
from scripts.chemical_reconstruction_aromatic_inputs import MASKS
from scripts.chemical_reconstruction_aromatic_ranking import rank_pool
from scripts.chemical_reconstruction_aromatic_union import secondary_phe_reference
from scripts.chemical_reconstruction_tyr_seed_control import geometric_start

from dvbfixer.chemical_reconstruction.cycle_audit import round_cycle_additions
from dvbfixer.chemical_reconstruction.cycle_source_intrinsic import run_source_intrinsic
from dvbfixer.chemical_reconstruction.cycle_source_placement import run_source_placement
from dvbfixer.chemical_reconstruction.cycle_source_pose import SourcePose
from dvbfixer.chemical_reconstruction.cycle_source_pose_audit import audit_source_return
from tests.test_chemical_reconstruction_source_pose import build_source


@pytest.mark.parametrize(("rotation", "expected"), [(-145., -30.), (-9., -9.), (0., 0.), (22., 22.), (100., 30.)])
def test_continuous_chi1_bound_uses_signed_constrained_rotation(rotation, expected):
    points = np.array([[0.,0.,0.], [1.,2.,3.], [-1.,1.,2.]])
    axis = np.array([1.,2.,-2.])/3
    target = Rotation.from_rotvec(axis*np.radians(rotation)).apply(points)
    angle, rmsd, _ = axial_bound(points,target,axis)
    best = Rotation.from_rotvec(axis*np.radians(expected)).apply(points)
    assert angle == pytest.approx(expected,abs=1e-12)
    assert rmsd == pytest.approx(np.sqrt(np.sum((best-target)**2)/len(points)),abs=1e-12)


def test_pose_alternatives_preserve_primary_and_skip_duplicate_orientations():
    def candidate(total, chi1, chi2):
        return dict(total=total, objective=0, movement=0, chi1=chi1, chi2=chi2)

    candidates = {
        "primary": candidate(0, -60, 90),
        "duplicate": candidate(1, 300, -270),
        "flip": candidate(2, -60, -90),
        "family": candidate(3, 60, 90),
    }
    ranking = dict(candidates=candidates, ranked="primary")
    roles, plain = choose(ranking, "TRP")
    assert roles == dict(primary="primary", alternative_chi2="flip", alternative_chi1="family")
    assert plain == ["primary", "duplicate", "flip"]
    for residue in ("PHE", "TYR"):
        assert choose(ranking, residue)[0] == dict(primary="primary", alternative_chi1="family")
    candidates["tilted"] = candidate(4, -60, 60)
    assert choose(ranking, "TYR")[0]["alternative_chi2"] == "tilted"
    assert choose(dict(candidates={}, ranked=None), "PHE") == ({}, [])


def test_virtual_indole_h_uses_both_angular_direction_and_distance():
    points = {"NE1":(0,0,0),"CD1":(-1,1,0),"CE2":(-1,-1,0)}
    acceptors = [SimpleNamespace(position=np.array(p),identity=i) for i,p in enumerate(
        [(3.2,0,0), (3.5,0,0), (1.,2.,0), (-1.,0,0)])]
    assert directed_contacts(points,acceptors) == [0]


def test_ring_error_partition_separates_motion_and_rejects_mirror_fit():
    points = np.array([[0., 0., 0.], [1., 0., 0.], [0., 2., 0.], [0., 0., 3.]])
    points -= points.mean(axis=0)
    moved = Rotation.from_euler("z", 36, degrees=True).apply(points) + [2., 1., 0.]
    terms = ring_error_terms(moved, points)
    assert terms["centroid_mse"] == pytest.approx(5.)
    assert terms["orientation_mse"] > 0
    assert terms["shape_mse"] == pytest.approx(0., abs=1e-12)
    assert sum(terms.values()) == pytest.approx(np.mean(np.sum((moved-points)**2, axis=1)))
    assert ring_error_terms(points*[-1., 1., 1.], points)["shape_mse"] > 0


def test_distorted_fixed_edge_only_missing_points_can_relax():
    template = np.array([[0., 0.], [1.4, 0.], [1., 1.], [0., 1.]])
    solver, fitted, start, _ = fit_edge(template, 1.42)
    assert solver.success
    np.testing.assert_array_equal(fitted[:2], [[0.,0.], [1.42,0.]])
    assert np.linalg.norm(fitted[2:]-start[2:]) > 1e-4
    assert np.linalg.norm(solver.fun) >= .02-1e-12  # immutable anchor mismatch


def test_axial_control_scales_only_parallel_to_edge():
    template = np.array([[2., 1.], [2., 3.], [3., 2.], [1., 4.]])
    solver, fitted, start, _ = fit_edge(template, 2.04, axial_scale=True)
    assert solver is None
    np.testing.assert_array_equal(fitted[:,1],start[:,1])
    np.testing.assert_allclose(fitted[:,0],1.02*start[:,0])
    np.testing.assert_array_equal(fitted[:2],[[0.,0.],[2.04,0.]])


def test_phenyl_choice_uses_half_open_interval_without_forcing_an_exchange():
    assert naming_choice(-90.,90.) == "keep"
    assert naming_choice(90.,-90.) == "exchange"
    assert naming_choice(89.,-89.) == "keep"
    assert naming_choice(-91.,91.) == "neither-in-range"


@pytest.mark.parametrize(("offset","expected"), [(1.,1),(-1.,-1),(0.,0),(0.0001,0)])
def test_phenyl_rounding_bound(offset, expected):
    points = np.array([[0,1,0],[0,0,0],[1,0,0],[1,offset,1]])
    assert guarded_sign(points) == expected
    assert guarded_sign(points+[10,-3,7]) == expected


def test_secondary_phenyl_exchange_is_coupled_and_involutive():
    from tests.test_chemical_reconstruction_cycle_audit import source_fixture

    _, _, _, reference = source_fixture("PHE", MASKS["PHE"].split("-"))
    swapped = secondary_phe_reference(reference)
    original_xyz = {o.identity.name:o.position for o in reference}
    swapped_xyz = {o.identity.name:o.position for o in swapped}
    assert swapped_xyz == dict(original_xyz, CD1=original_xyz["CD2"], CD2=original_xyz["CD1"],
                               CE1=original_xyz["CE2"], CE2=original_xyz["CE1"])
    assert secondary_phe_reference(swapped) == reference


@pytest.mark.parametrize("parent", ["PHE", "TRP"])
def test_aromatic_seed_exact_named_transport(parent, tmp_path):
    source = build_source(parent, MASKS[parent].replace("-", " "))
    records = run_source_intrinsic(source, tmp_path/"intrinsic")
    qualified = [r for r in records if r.solver.success and r.solver.raw_audit.passed and r.solver.rounded_audit.passed]
    assert len(qualified) == 2
    for r in qualified:
        for label in range(8):
            pose = SourcePose(source.problem.source, source.admission, r.solver, label)
            x = geometric_start(source.admission.context, pose, label, parent)
            raw = pose.additions(x)
            audits, findings = audit_source_return(source, r.solver, label, x, raw, round_cycle_additions(raw))
            assert not set(findings)-{"raw-geometry","rounded-geometry"}
            assert len(pose.ring) == (9 if parent == "TRP" else 6)
            for audit in audits.values():
                assert audit.global_l_status == "passed"
                attachment = [t for t in audit.terms if t.kind == "angle" and
                              tuple(a.name for a in t.atoms) in (("CB","CG","CD1"), ("CB","CG","CD2"))]
                assert len(attachment) == 2 and all(t.passed for t in attachment)


@pytest.mark.parametrize("parent", ["PHE", "TYR", "TRP"])
def test_observed_cb_anchors_geometric_start(parent, tmp_path):
    source = build_source(parent, MASKS[parent].removeprefix("CB-").replace("-", " "))
    context = source.admission.context
    target, = source.problem.source.targets
    cb, = (o for o in context.observations if o.identity.component == target and o.identity.name == "CB")
    record = next(r for r in run_source_intrinsic(source, tmp_path/"intrinsic")
                  if r.solver.success and r.solver.raw_audit.passed and r.solver.rounded_audit.passed)
    pose = SourcePose(source.problem.source, source.admission, record.solver, 0)
    additions = pose.additions(geometric_start(context, pose, 0, parent))
    cg, = (o for o in additions if o.identity.name == "CG")
    bond, = (m for m in context.metrics if m.kind == "bond" and set(m.atoms) == {cb.identity, cg.identity})
    assert cb.identity not in {o.identity for o in additions}
    assert np.linalg.norm(np.subtract(cg.angstrom, cb.angstrom)) == pytest.approx(bond.target, abs=1e-10)
    observed_cg = np.array(cg.angstrom) + [0.07, -0.05, 0.02]
    moved = pose.additions(geometric_start(context, pose, 0, parent, observed_cg=observed_cg))
    ring = {a.identity:a.angstrom for a in moved if a.identity in pose.ring}
    np.testing.assert_allclose(ring[cg.identity], observed_cg, atol=1e-10, rtol=0)
    for atom in additions:
        if atom.identity in ring:
            assert np.linalg.norm(ring[atom.identity]-observed_cg) == pytest.approx(
                np.linalg.norm(np.subtract(atom.angstrom,cg.angstrom)), abs=1e-10)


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
