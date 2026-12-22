import numpy as np
import pytest
from scripts.light_arg_ablation import constrained, metrics


def test_h_is_fixed_even_during_finite_differences():
    seen = []

    def objective(x):
        seen.append(x.copy())
        return np.sum((x - 3) ** 2)

    result = constrained(
        objective, np.zeros(16), method="L-BFGS-B", bounds=[(-2, 2)] * 4 + [(-6, 6)] * 12
    )
    assert result.success
    np.testing.assert_allclose(result.x[:4], 2)
    assert not np.any(np.array(seen)[:, 4:])
    with pytest.raises(ValueError, match="parameterization"):
        constrained(objective, np.ones(16), bounds=[(-1, 1)] * 16)


def test_expanded_contacts_gate_both_hits():
    row = dict(
        pdb_sha="a", after_failed="", after_site="1", after_local="0",
        after_wide="1", sym_rmsd="1", exact_rmsd="1.1",
    )
    assert metrics(row, "after_") == dict(quality=0, sym_hit=0, exact_hit=0, wide=1)
    row["after_wide"] = "0"
    assert metrics(row, "after_") == dict(quality=1, sym_hit=1, exact_hit=0, wide=0)
    assert not metrics({}, "after_")["quality"]
