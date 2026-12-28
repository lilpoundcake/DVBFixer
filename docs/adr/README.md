# Architecture decisions

These records explain why a boundary exists. For available operations check
the current command guides and profile policy. A historical scope describes
the rollout at the time of the decision.

| ADR | Current scope |
|---|---|
| [0001 Bearer principals](0001-static-bearer-authentication.md) | Static bearer mode and workspace ownership. See 0014 for password mode. |
| [0002 Origin and resource limits](0002-api-origin-and-resource-limits.md) | Shared baseline; profiles can tighten limits. |
| [0003 Manifest locks](0003-workspace-manifest-locking.md) | Same-host filesystem coordination. |
| [0004 systemd resource boundary](0004-systemd-resource-boundary.md) | Standalone systemd deployment only. |
| [0005 Request observability](0005-api-request-observability.md) | Request IDs and operational logs. See 0014 for retained records. |
| [0006 Metrics](0006-api-metrics.md) | Optional process-local metrics. |
| [0007 Application boundaries](0007-api-application-boundaries.md) | Node transport and Python science. |
| [0008 Naming V1](0008-naming-v1-input-and-backend-scope.md) | Naming input and backend limits; see 0016 for Amber19SB. |
| [0009 Versioned workflows](0009-versioned-workflows-and-compatibility.md) | Managed jobs and compatibility. Specialized synchronous routes also exist. |
| [0010 Diffusion boundary](0010-experimental-diffusion-gap-reconstruction-boundary.md) | Historical internal phase; isolation and validation still apply. |
| [0011 Diffusion CLI](0011-experimental-diffusion-cli.md) | Historical initial promotion; 0015 updates scope and publication. |
| [0012 xTB and Probe](0012-remove-xtb-refinement-and-repair-probe.md) | Production xTB removal and optional Probe diagnostics. |
| [0013 Runtime profiles](0013-runtime-profiles.md) | Installation, Desktop lifecycle and OneQ execution. |
| [0014 OneQ administration](0014-oneq-administration.md) | Password sessions, storage controls and audit retention. |
| [0015 Diffusion workflows](0015-diffusion-workflows.md) | Experimental integration, replay and completion index. |
| [0016 Amber19SB](0016-amber19sb.md) | GROMACS topology admission and naming. |
| [0017 Alternate locations](0017-altlocs.md) | Source-bound residue selection. |
