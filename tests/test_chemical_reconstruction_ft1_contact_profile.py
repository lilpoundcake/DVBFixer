import hashlib
import json
from pathlib import Path

import pytest

from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import CONTACT_PROFILE_SHA256
from dvbfixer.chemical_reconstruction.cycle_ft1_readback import read_ft1_unit
from dvbfixer.chemical_reconstruction.cycle_ft1_unit import run_ft1_unit
from tests.test_chemical_reconstruction_ft1_contract import ROWS, problem_for


@pytest.mark.parametrize("exact", [False, True])
def test_contact_profile_must_be_explicit_at_readback(tmp_path, exact):
    profile = Path(__file__).parents[1]/"docs/plans/chemical-reconstruction-ft1-contact-numerical-v2.md"
    assert hashlib.sha256(profile.read_bytes()).hexdigest() == CONTACT_PROFILE_SHA256
    problem = problem_for(ROWS[4])  # Strict polygon refusal, no optimizer or starts.
    path = tmp_path/"unit"
    branches = run_ft1_unit(problem, path, exact_contact=exact)
    assert read_ft1_unit(problem, path, exact_contact=exact) == branches
    with pytest.raises(ValueError):
        read_ft1_unit(problem, path, exact_contact=not exact)
    if exact:
        manifest_path = path/"manifest.json"
        manifest = json.loads(manifest_path.read_bytes())
        manifest["profile_sha256"] = "0"*64
        manifest_path.write_text(json.dumps(manifest))
        with pytest.raises(ValueError, match="contact-profile-pin"):
            read_ft1_unit(problem, path, exact_contact=True)
