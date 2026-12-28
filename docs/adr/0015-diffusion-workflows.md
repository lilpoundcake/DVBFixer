# ADR 0015: Experimental diffusion workflows and publication

Status: Accepted. Updates the initial scope of ADRs 0010 and 0011.

## Context

Multiple callers need the same admission and evidence checks. Some target
filesystems lack atomic no-replace directory rename.

## Decision

Keep MODELLER as default. Explicit model, sequential batch/resume, ZBS,
Homology and eligible GUI paths share profile-specific checks. New
Protpardelle requests use cc94 CUDA or MPS; cc89 is frozen replay only.
Protenix CUDA has its own conditioning semantics. Never switch profiles,
devices or backends silently. Preserve frozen requests; report prepared
observations separately from generated atoms.

Validate candidates, trace digests, provenance and matching `.dat` before
publication. Prefer exclusive directory rename. Where unsupported, exclusively
reserve a fresh directory, persist payloads and atomically commit `bundle.json`
last without replacement.

## Consequences

Resume verifies the complete index and artifacts. Never adopt an incomplete
reservation. Case-specific geometry checks do not qualify a profile for other
inputs. Consult the [model guide](../commands/model.md) for admission.
