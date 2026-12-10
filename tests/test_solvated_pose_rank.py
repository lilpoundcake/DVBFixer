from scripts.probe_solvated_pose_rank import mobile_hydrogens


def test_boundary_h_relaxes_only_if_generated():
    graph = {"CG": {"CB", "HG"}, "CB": {"CA", "CG", "HB2", "HB3"}, "CA": {"CB", "HA"},
             "HG": {"CG"}, "HB2": {"CB"}, "HB3": {"CB"}, "HA": {"CA"}}
    elements = {name: name[0] for name in graph}
    # HB3 belongs to the source. HA is generated but two heavy bonds away.
    assert mobile_hydrogens({"CG"}, elements, graph, {"CG", "HG", "HB2", "HA"}) == {"HG", "HB2"}
