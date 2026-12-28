# ADR 0014: OneQ Full accounts and retained records

Status: Accepted. Extends ADRs 0001, 0002 and 0005.

## Context

Hosted users need revocable sessions and owner-level storage controls.
Workspace sharing and administrative inspection require distinct permissions.

## Decision

Persistent Full may bootstrap password administration. `accounts.ts` stores
Argon2id hashes, session digests, users and settings in `_admin/accounts.sqlite`.
Password mode replaces bearer login; startup refuses a downgrade while that
database exists. Preserve HTTPS, Secure/HttpOnly/SameSite=Strict cookies,
same-origin client checks, per-tab session binding and revocation. Keep at
least one enabled, non-expiring administrator. Demo uses bearer authentication.

Normal workspace routes check manifest roles. Explicit admin routes check
administrator privileges and audit sensitive actions. Preserve owner and
aggregate quotas, reserve space, recoverable trash and explicit purge.
Account deletion reserves the identity until permanent removal succeeds.

## Consequences

Password-mode SQLite access and event rows are pruned on request activity.
`DVBFIXER_AUDIT_LOG=jsonl` separately enables daily request audit files in
`_audit/` (server default off). Both use `DVBFIXER_AUDIT_RETENTION_DAYS`
(default 90, range 1–3650). Trash expiry, platform logs and backups have
separate policies. Verify SQLite locking and restore on the actual volume
before migration. See [administration](../administration/README.md) and
[deployment](../../deploy/oneq/DEPLOYMENT.md).
