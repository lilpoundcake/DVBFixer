import random

import pytest
from scripts import h_seed_stress as stress


@pytest.mark.parametrize("seed", [41, 42, 43])
def test_worker_evidence(seed):
    run = dict(
        seed=seed,
        command=[
            "python",
            "-m",
            "scripts.h_seed_stress",
            "worker",
            str(seed),
            "folder",
            *stress.CPU.FLAGS,
        ],
    )
    call = dict(
        seed=seed,
        hash_seed=str(seed),
        numpy_seed=seed,
        draws=100,
        first=random.Random(seed).random(),
    )
    cpu = [["CPU", "1"]]
    stress.verify_seed(seed, run, cpu, [call])
    for bad in (
        dict(seed=1),
        dict(hash_seed="1"),
        dict(numpy_seed=1),
        dict(draws=0),
        dict(first=random.Random(1).random()),
    ):
        with pytest.raises(ValueError):
            stress.verify_seed(seed, run, cpu, [call | bad])
    for platforms in ([], [["CPU", "2"]], [*cpu, ["Metal", "1"]]):
        with pytest.raises(ValueError):
            stress.verify_seed(seed, run, platforms, [call])


def test_heavy_is_name_sensitive(monkeypatch):
    site = ("a", 9, "A")
    atoms = {(*site, n): b" " * 30 + bytes([i]) * 24 for i, n in enumerate(stress.trial.NAMES)}
    monkeypatch.setattr(stress.trial, "inventory", lambda raw: atoms)
    before = stress.heavy(b"", site)
    a, b = (*site, "NH1"), (*site, "NH2")
    atoms[a], atoms[b] = atoms[b], atoms[a]
    assert stress.heavy(b"", site) != before


def test_denominator_includes_failures():
    assert len(set(stress.CASES)) == 6
    assert stress.SEEDS == (41, 42, 43)
    assert not any(stress.trial.outcomes({"failed": "unpublished"}, True).values())
    row = dict(
        pdb_sha="p",
        after_failed="",
        after_site="1",
        after_wide="1",
        sym_rmsd="0.5",
        exact_rmsd="0.5",
    )
    assert stress.trial.outcomes(row, True) == dict(broad=1, quality=0, sym_hit=0, exact_hit=0)
