from types import SimpleNamespace

import pytest
from scripts import probe_pregrid_rescue
from scripts.probe_pregrid_rescue import separation_only


@pytest.mark.parametrize(("raw", "rounded", "eligible"), [
    (("generated-context-minimum-separation",), ("generated-context-minimum-separation",), True),
    (("generated-context-minimum-separation", "chirality"), ("generated-context-minimum-separation",), False),
    (("generated-context-minimum-separation",), (), False),
    ((), ("generated-context-minimum-separation",), False),
])
def test_private_search_requires_isolated_separation_failure_before_and_after_rounding(raw, rounded, eligible):
    proposal = SimpleNamespace(status="rejected", raw=object(), rounded=object(),
                               raw_audit=SimpleNamespace(findings=raw), rounded_audit=SimpleNamespace(findings=rounded))
    assert separation_only(proposal) is eligible


def test_frozen_pose_cannot_be_substituted_by_an_ordinary_success(monkeypatch):
    ordinary = ((), ())
    monkeypatch.setattr(probe_pregrid_rescue, "repair_sidechain", lambda *args: ordinary)
    args = (b"", None, None, None, "MET", "MET", ["CG", "SD", "CE"], {})
    assert probe_pregrid_rescue.repair(*args) is ordinary
    with pytest.raises(ValueError, match="requires a reproduced pregrid refusal"):
        probe_pregrid_rescue.repair(*args, frozen={"angles": [-90, 0, 0]})
