# Administer OneQ Full

[Profiles](../profiles.md) · [Deployment](../../deploy/oneq/DEPLOYMENT.md) ·
[Backup and upgrade](../../deploy/oneq/UPGRADE.md) · [Admin API](../api/admin.md)

Use `/admin` on persistent OneQ Full with password accounts. Check
`GET /api/health`: expect `profile: "oneq-full"`, `passwords: true`,
`status: "ready"` and no `temporaryStorage: true`. For bearer deployments,
manage credentials through [principal configuration](../api/authentication.md#bearer-credentials).
The terminal image uses platform access controls.

## First sign-in and migration

Follow the [deployment runbook](../../deploy/oneq/DEPLOYMENT.md) for the
single replica, HTTPS origin, `/data` mount, SQLite requirements and secrets.
Before migrating, snapshot the stopped service. Preserve the legacy owner and
case-sensitive principal IDs. Use a distinct bootstrap administrator for a
migration: reusing an existing ID grants that identity administrator access.

1. Change the initial password and sign in again. Establish a second
   administrator for recovery. Keep at least one active administrator without
   an expiration date. Bootstrap secrets cannot reset an existing database.
2. Verify imported accounts under **Users**. They start disabled. Confirm
   each identity, issue a private temporary password and enable access.
   Verify ownership and sharing with a regular user. Update bearer clients
   to use [password sessions](../api/sessions.md) before resuming work.
3. Remove the initial password and migration secret. Keep the bootstrap
   username and legacy owner configured. Verify a replacement instance
   preserves users, limits and workspaces. Startup refuses bearer mode while
   `/data/_admin/accounts.sqlite` exists.

## Roles and account recovery

Use [workspace roles](../api/authentication.md#workspace-roles) for
collaboration. Administrator rights include inspecting other users' files
and hidden diagnostics, cancelling jobs and managing trash. Grant these
rights only to trusted operators.

For a lost password, verify the user and reset it under **Users**. Password
changes, disabling an account and changing its administrator role revoke
sessions. For suspected compromise, disable the account, review **Audit** and
**Jobs**, and cancel unwanted work explicitly. Signing out leaves accepted
jobs running.

| Action | Consequence |
|---|---|
| **Users → Delete** | Removes login, sessions and administrator rights. Reserves the ID and retains files, quota usage and sharing. |
| **Deleted → Restore** | Returns a disabled ordinary account. Confirm identity before enabling it with a new temporary password; retained sharing still applies. |
| **Deleted → Delete files** | Permanently removes owned projects, runs and trash. The deleted identity remains reserved. |
| **Deleted → Delete permanently** | Also removes the identity and its ACL entries in other owners' projects, freeing the username. The configured legacy owner is protected. |

Confirm the exact username and verify a backup before irreversible cleanup.
If cleanup is incomplete, check active jobs and storage, refresh and retry.
Some files may already have been deleted. Access and audit history have
their own retention period.

## Storage and trash

For `507`, check all of these limits. A shared workspace counts once against
its owner, even when a writer submits the job. Lowering a quota preserves
existing files. Running tools can temporarily exceed application checks;
monitor physical free space and scratch storage separately.

| Control | Default and interpretation |
|---|---|
| Per workspace | 5 GiB; `DVBFIXER_GUI_WORKSPACE_QUOTA_BYTES=0` disables this check on persistent Full. |
| **Storage** default per owner | 5 GiB across owned projects. Under **Users**, blank inherits; zero blocks writes. |
| Aggregate project quota | Zero disables this limit. |
| Free-space reserve | 64 MiB. Increase for expected runtime peaks. |
| **Trash days** | 7 days; zero disables automatic expiry. The server checks hourly. |

Failed runs, diagnostics and trash consume quota. Under **Storage → Trash by
user**, verify the owner and restore the project before its files. Restoring
preserves project identity and sharing. Permanent deletion releases space;
**Empty trash** spans the selected owner's workspaces. Retry busy items after
jobs finish. Shortening retention can expire older items at the next check.

## Investigate a run

1. In **Jobs**, locate the workspace, submitter and job. Check terminal
   status after requesting cancellation. The dashboard covers retained
   jobs in active projects.
2. Use **Files** for audited read-only inspection. Check `export-report.json`
   for omissions in debug archives. Share only necessary files through an
   approved channel; exports can contain original structures and logs.
3. Correlate request IDs with **Logs**. Review account changes and operator
   actions in **Audit**. Each view returns the latest 500 records. Database
   retention uses `DVBFIXER_AUDIT_RETENTION_DAYS` (default 90). Optional
   [stdout and JSONL logs](../api.md#access-logs) are separate. Check OneQ
   for platform events and [metrics](../api.md#metrics) for process load.

## Backup and restore

Use the [upgrade and rollback procedure](../../deploy/oneq/UPGRADE.md).
Drain or cancel jobs, stop the replica and back up **all of `/data`**
together, including account state, hidden files, manifests, runs and trash.
Protect backups as confidential. A workspace download cannot restore accounts.
Test a restore on an isolated volume with the matching image and configuration.
Verify login, limits, private workspace isolation, sharing and representative
downloads before reopening access. Interrupted jobs require explicit resubmission.
