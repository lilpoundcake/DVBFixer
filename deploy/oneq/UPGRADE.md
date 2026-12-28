# OneQ backup, upgrade and rollback

Use one writer at a time. Disable autoscaling and overlapping revisions.
Record the current and proposed image digests, commits, profile, storage
class, mount, ownership, authentication mode, legacy owner, limits and
secret **references**. Keep the old image available. Agree on a recovery
point and downtime with the data owner.

## Migrating from a retired deployment

The former `oneq-pilot` server setting is rejected at startup. Full and Demo
retain the historical denial code for [API compatibility](../../docs/adr/0009-versioned-workflows-and-compatibility.md).
Demo now uses temporary storage; never point it at an existing project volume.

For retained projects, follow the stopped backup procedure below. If the
old data root was `/data/dvbfixer`, restore the **contents** of that directory,
including hidden files, to the root of a fresh volume mounted at `/data`.
If the old root was `/data`, restore its contents directly. Keep the original
volume untouched. Rehearse persistent Full with the same bearer identities and
legacy owner before considering password migration. Review the additional Full
capabilities and [licensing requirements](INVENTORY.md) before granting access.

## Persistent Full

1. Close ingress to users and automation, block new jobs and drain or cancel
   existing work. Allow shutdown time beyond `DVBFIXER_SHUTDOWN_GRACE_MS`.
   Interrupted jobs do not resume.
2. **Stop the application and verify that no writers remain.** Confirm the
   Pod, child processes and other volume clients have exited. Prevent
   automatic restart. A quiet queue alone leaves background writes possible.
3. **Now snapshot the entire `/data` volume.** Preserve ownership, modes,
   manifests, ACLs, hidden files, runs, trash, audit data and `_admin/`
   including `accounts.sqlite` and any journals. Protect backups as sensitive
   account and project data. Record the snapshot ID and time. Retain the
   untouched recovery point through acceptance.
4. Restore to a **separate** dedicated volume, isolated from users. Check
   UID 10001 access, file checksums and SQLite locking and sync. Start the
   candidate against the copy at `/data`, using matching identity settings.
   Verify manifest and account compatibility, original workspace IDs,
   permissions, quotas, trash, inputs, outputs and a new test job.
   For bearer-to-password migration follow the
   [first-start sequence](DEPLOYMENT.md#3-set-up-users-and-secrets).
5. Stop the rehearsal instance. Start only the approved digest on the
   intended production volume. Repeat [verification](DEPLOYMENT.md#6-verify-the-deployment)
   and [target checks](ACCEPTANCE.md#target-host) before reopening ingress.
   Keep principal IDs case-sensitive and stable. Review trash retention
   before admitting users; shorter retention can expire old entries.

## Rollback

Close ingress, drain or cancel jobs, stop the new instance and verify no
writers remain. Preserve a separate snapshot of the failed state. Check
the old digest against an isolated restore of compatible data. Never assume
an older image can read newer manifests or account schemas. If necessary
restore the pre-upgrade snapshot to a fresh volume and reconcile later writes
with the owner before reopening. Restore matching configuration and authorized secrets.
Never delete the password database to force bearer startup.

Restoring SQLite can revive unexpired sessions that were revoked after the
snapshot. With ingress restricted to recovery operators, invalidate restored
sessions before reopening. Use administrator password resets or disable the
affected accounts; recovery administrators must rotate their own passwords
and sign in again. Reconcile post-snapshot deletions, password and role changes,
expirations, ACLs and token rotations against independent records. Verify that
old sessions fail and that at least one authorized administrator can sign in.

If a crash leaves a lock whose owner cannot be verified, especially after
a hostname change, stop and investigate with the storage operator. Never
automatically remove foreign locks. Reopen only after a single verified
writer passes the same checks.

## Temporary Full, Demo and CLI

- **Temporary web:** download needed files before shutdown. Stop the old
  instance, replace the Pod with fresh `/tmp`, and deploy the selected
  digest with its matching configuration. Check the temporary warning.
  There is no automatic migration to a PVC or recovery of discarded data.
- **CLI:** block terminal access and scheduled commands, finish or stop all
  processes, stop the container and verify no writers before snapshotting
  its dedicated data volume. Test the chosen digest on a restored copy.
  Verify saved reports and a new [CLI run](CLI.md) before resuming access.

Discard private temporary storage on secret rotation. Never copy `/tmp`
license files into persistent data or backups.
