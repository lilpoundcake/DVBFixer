# ADR 0013: Installation and runtime profiles

Status: Accepted. Records implemented behavior.

## Context

Scientific dependencies, local application lifecycle and hosted permissions
change independently. An installed command may be unavailable in a web profile.

## Decision

Standard provides the CLI and scientific stack, including PySCF/RESP.
Desktop inherits Standard and adds the built GUI and Node. `dvbfixer gui`
manages a loopback instance scoped to prefix and data directory. Check readiness,
authentication configuration, build identity and activity before reuse or
replacement. Keep private control state separate from workspace data.

OneQ has two CPU web profiles: Full (`oneq-full`) and restricted Demo
(`oneq-demo`). Enforce the selected profile on the server for both discovery
and execution. Full can use persistent or explicitly temporary storage; Demo
is disposable. Never silently substitute temporary storage for a failed mount.
The terminal-only `cli` starts no GUI or HTTP service.

## Consequences

Use the [profile matrix](../profiles.md). Test [Desktop](../commands/gui.md)
independently from [OneQ](../../deploy/oneq/README.md).
Terminal access requires platform isolation. Local smokes cannot establish
target storage, network, licensing or resource readiness.
