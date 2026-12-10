from types import SimpleNamespace

import pytest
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
