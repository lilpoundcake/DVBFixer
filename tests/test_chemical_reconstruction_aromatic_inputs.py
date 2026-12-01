import json

import pytest
from scripts.chemical_reconstruction_aromatic_inputs import pinned


def test_source_projection_wire_contains_only_observed_positions():
    from dvbfixer.chemical_reconstruction.cycle_solve_plan import record_bytes
    from tests.test_chemical_reconstruction_cycle_s1 import source_plan

    problem, _, admission = source_plan("TRP")
    wire = json.loads(record_bytes(admission))
    observations = wire["context"].pop("observations")
    assert observations == json.loads(record_bytes(problem.source.observations))
    assert problem.source.ownership.generated.isdisjoint(o.identity for o in problem.source.observations)
    remaining = json.dumps(wire)
    assert '"position"' not in remaining and '"ideal_position"' not in remaining


def test_modified_cohort_bytes_fail_before_decode(tmp_path):
    p = tmp_path/"problem.json"
    p.write_text("{}")
    with pytest.raises(ValueError, match="digest mismatch"):
        pinned(p, "0"*64)
