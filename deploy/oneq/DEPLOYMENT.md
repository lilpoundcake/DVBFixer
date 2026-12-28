# Deploy DVBFixer on OneQ

This guide covers the `oneq-full` CPU image. Build the GUI and CLI from
the same revision. Startup checks that their release versions match. Use one
Linux/amd64 replica behind private HTTPS. The image supports persistent
projects and disposable sessions. It includes no GPU runtime or diffusion
weights. For the separate pilot and demo builds, see the [profile guide](README.md).

## 1. Build and verify the image

Use the repository root as the build context and `deploy/oneq/Dockerfile`
as the Dockerfile. Select the final `full` stage (default). Leave the entrypoint
and command unchanged. The build runs tools on the builder architecture and
stages amd64 binaries, including when the builder is ARM64.

```sh
git rev-parse HEAD
docker build --platform linux/amd64 -f deploy/oneq/Dockerfile -t dvbfixer:oneq-full .
python3 deploy/oneq/smoke.py --full dvbfixer:oneq-full
python3 deploy/oneq/smoke.py --full --persistent dvbfixer:oneq-full
```

The tests use disposable local storage and run without a MODELLER key.
For a same-tab account switch and session expiry check, install Chrome and
make `playwright-core` available to Node on the test host, then run
`python3 deploy/oneq/smoke.py --full --browser dvbfixer:oneq-full`.
Signing out or receiving a 401 during an active session reloads the page.
Save edits before signing out.

Review [distribution and operator requirements](README.md#inventory-and-review)
before publishing to an approved private registry. Record the commit and
image digest and deploy by digest. Several builds can share a version number.

## 2. Configure OneQ

1. Start with one replica, 4 CPUs and 8 GiB RAM for evaluation. Disable
   autoscaling and overlapping revisions. Run as UID/GID `10001:10001`
   with a read-only root filesystem and a private writable `/tmp` for
   scratch files and runtime secrets. Size scratch space for concurrent jobs.
2. Choose a storage mode below. Apply the values from
   [full.env.example](full.env.example), replacing the example owner.
   Enter raw values in OneQ fields, without shell quotes or `export`.
3. Configure the secrets and browser origin below. Route the private HTTPS
   hostname to container port `5173` over HTTP. Forward `Authorization`,
   preserve the host, disable buffering for server-sent events (SSE), and
   allow long-lived connections. Set the ingress upload limit accordingly.
   Keep the container port inaccessible to external clients.
4. Allow outbound HTTPS to `files.rcsb.org` if users need **Fetch from PDB**.
   Local uploads work without this access. Start the application and perform
   the [acceptance checks](#6-verify-the-deployment).

### Persistent projects

Mount a dedicated persistent volume claim (PVC) at exactly `/data`.
Set these values, replacing smaller quotas inherited from earlier deployments:

```dotenv
DVBFIXER_SERVER_PROFILE=oneq-full
DVBFIXER_GUI_DATA_DIR=/data
DVBFIXER_GUI_MAX_UPLOAD_BYTES=104857600
DVBFIXER_GUI_WORKSPACE_QUOTA_BYTES=5368709120
```

Grant UID 10001 read, write and directory traversal on the mounted filesystem.
The mount hides the image directory and its permissions. Startup checks the
mount and tests creation, rename, readback and deletion. A missing or
unwritable volume stops startup. `/data/dvbfixer` is a pilot-only mount option.

### Disposable sessions

Use the same settings with `DVBFIXER_GUI_DATA_DIR=/tmp/dvbfixer` and omit
the PVC. This is the image default. The service creates a private directory
with mode `0700`. Limits are capped at 1 MiB per upload and 16 MiB per
workspace. Download files before replacing the container or changing modes.
Temporary projects are never copied automatically to `/data`.

## 3. Set up users and secrets

### Password accounts and administration (persistent OneQ)

Use one replica, TLS at the ingress and a dedicated `/data` volume supporting
SQLite file locking, durable sync and rollback journals. Verify these properties
on the target storage class before enabling accounts. Back up the entire volume
with the application stopped. Keep the application and API on the same origin
and configure the public HTTPS origin as described below.

1. Set `DVBFIXER_BOOTSTRAP_ADMIN_USERNAME=operator`. For a new installation set
   `DVBFIXER_LEGACY_WORKSPACE_OWNER=operator` too. Inject
   `DVBFIXER_BOOTSTRAP_ADMIN_PASSWORD` through OneQ Secrets (12–256 characters).
   Never put passwords in the image, checked-in environment file or URL.
2. For migration, preserve the original legacy owner and supply the existing
   `DVBFIXER_AUTH_PRINCIPALS` at first startup. The database imports their
   case-sensitive IDs once. Use a distinct bootstrap ID to avoid assigning an
   existing account administrator privileges. Bearer clients stop working in
   password mode. Imported users start disabled. Workspace ownership and ACLs
   continue to reference their original IDs.
3. Open `/admin`, change the initial password, then sign in again. In **Users**,
   select **Reset password and sign out all sessions**, set temporary passwords
   and enable migrated accounts. Deliver each password
   privately. New and reset passwords require a change on the next sign-in.
   Keep a second administrator for recovery. The bootstrap password cannot
   reset an existing database.
4. Remove the bootstrap password and old principal secret after setup. Keep the
   bootstrap username and legacy owner configured. Replace the Pod and verify
   that `/data/_admin/accounts.sqlite`, accounts, limits and workspaces persist.
   Startup refuses a switch back to bearer mode while the database is present.

Sessions use Secure, HttpOnly, SameSite=Strict cookies. They expire after 24 h
or 30 days with Remember me. Five failed logins lock an account for 15 minutes.
Password changes, blocking and role changes revoke sessions. **My account**
opens `/account` with editable display name and contact email, per-workspace
storage and active sessions. Users can sign out other sessions or explicitly
choose **Change password**. Only temporary passwords trigger a mandatory change.

**Users → Delete** requires the exact username. It removes the password,
sessions and administrator role while retaining the identity, project data
and ACLs. Files still count toward storage. **Deleted → Restore** returns
the account to the list as a disabled user. Enable it with a new temporary
password only after confirming the owner's identity. Both actions are audited.

In **Users → Deleted**, type the exact username to confirm either irreversible action:

- **Delete files** permanently removes all owned projects, runs and trash. The
  account remains in Deleted and can be restored without those files.
- **Delete permanently** also removes the account and its access to other
  owners' projects (including trashed projects), freeing the username. The
  configured legacy owner must remain available for server startup.

Both operations check for active jobs before deleting files. If cleanup is
interrupted, refresh the list and retry. The account stays reserved until
cleanup succeeds. Audit and access records follow their normal retention policy.

**Storage** sets the default per owner (5 GiB), aggregate project quota
(0 = unlimited) and minimum free reserve (64 MiB). **Users** overrides the
default per account (blank = inherit, zero = block writes). Shared projects
count once against the owner. Trash, failed runs and diagnostics count too.
The deployment's per-workspace quota still applies independently. These are
application checks at admission and publication. Running subprocesses can
temporarily exceed limits; maintain physical storage limits and monitoring.
Lowering quotas preserves existing files. Size the reserve for runtime peaks.

**Trash** opens directly from the storage indicator. Use **Open trash in a new
tab** beside the dialog title to manage the same items on the account page.
Owners can restore files and projects, permanently delete individual entries or empty
their trash. Administrators select a user under **Storage → Trash by user**.
Permanent deletion releases quota. Restoring a project restores its original
ID and sharing permissions. Files deleted before this upgrade return to
`files/imports` because their original paths were not recorded. A conflicting
file is never overwritten. Restore the project first to access its file trash.
**Empty trash** covers all workspaces of the selected account. A busy workspace
keeps its items until you retry after its jobs finish. The dialog reports
how many items were deleted and how many remain.

The password server checks for expired entries hourly. The default retention
is **7 days**; change **Storage → Trash days** (0 disables expiry). Existing
trash gets a full retention period from the first upgraded startup. Shortening
the period can make older items eligible on the next check. Restore, purge
and automatic expiry are audited. Back up the volume before upgrading.

The standalone server serves precompressed Brotli and gzip JS/CSS when the
client accepts them. Preserve `Vary: Accept-Encoding` through ingress. The
login page loads independently of the workspace and 3D viewer.

**Dashboard** and **Jobs** summarize managed runs in retained active projects.
**Files** allows audited read-only access including hidden diagnostics. Debug
archives include available logs, job metadata and recorded inputs/outputs with
matching digests; inspect `export-report.json` for omissions. Treat exports
as confidential. **Logs** shows recent API activity and **Audit** shows
account operations and administrative access (latest 500 each, retention via
`DVBFIXER_AUDIT_RETENTION_DAYS`, default 90). Platform logs stay in OneQ.

For local acceptance with Chrome and `playwright-core` available to Node:
`node deploy/oneq/admin-smoke.cjs dvbfixer:oneq-full`. This uses a disposable
Docker volume and replaces the container during the test.

### Bearer accounts (legacy mode and disposable sessions)

Generate a distinct token for each user in a private terminal outside CI:

```sh
node -e "const c=require('node:crypto');const t=c.randomBytes(32).toString('base64url');console.log('token:',t);console.log('sha256:',c.createHash('sha256').update(t).digest('hex'))"
```

Deliver the 43-character token privately to its user for browser sign-in.
In OneQ Secrets, set `DVBFIXER_AUTH_PRINCIPALS` to a single JSON object.
Replace each placeholder with the corresponding 64-character lowercase hex
digest. Never put raw tokens in the JSON, URLs, build arguments or logs.

```json
{"version":1,"principals":[{"id":"alice","tokenSha256":"<alice-digest>"},{"id":"bob","tokenSha256":"<bob-digest>"}]}
```

IDs are case-sensitive, 1–64 characters, starting with a letter or digit;
use ASCII letters, digits, `.`, `_` and `-`. Keep IDs stable when rotating
tokens. Set `DVBFIXER_LEGACY_WORKSPACE_OWNER` to the registered ID that
should own older workspaces without an owner. This is required with multiple
principals. Existing workspace owners control reader and writer access.

### Shared settings

Optionally inject `KEY_MODELLER` as a separate runtime secret after confirming
licensing for all service users. The launcher validates it and keeps accepted
credentials in private temporary storage. An absent or invalid key disables
MODELLER-dependent operations. Replace the Pod after secret changes.

Set `DVBFIXER_CORS_ALLOWED_ORIGINS` to a JSON array of exact browser origins,
including any nonstandard port. Example OneQ field value:

```json
["https://structures.example.org"]
```

Use the actual HTTPS origin with no path or trailing slash. Avoid wildcards.

## 4. Environment reference

These are recommended OneQ values from the example. Explicit settings take
precedence over server defaults, subject to temporary storage caps.

| Variable | OneQ value | Purpose |
|---|---|---|
| `DVBFIXER_SERVER_PROFILE` | `oneq-full` | Required by the full image entrypoint. |
| `DVBFIXER_GUI_DATA_DIR` | `/data` or `/tmp/dvbfixer` | Selects storage mode. |
| `DVBFIXER_HOST` | `0.0.0.0` | Listen on container interfaces. |
| `DVBFIXER_ALLOW_INSECURE_REMOTE` | `1` | Acknowledge internal HTTP behind TLS termination. |
| `DVBFIXER_PORT` | `5173` | Match the service target port. |
| `DVBFIXER_CORS_ALLOWED_ORIGINS` | JSON array | Allowed browser origins; see section 3. |
| `DVBFIXER_AUTH_PRINCIPALS` | Bearer mode or initial migration | Individual bearer token digests. |
| `DVBFIXER_BOOTSTRAP_ADMIN_USERNAME` | Password mode | Enables persistent account management. |
| `DVBFIXER_BOOTSTRAP_ADMIN_PASSWORD` | First startup only | Temporary administrator password, supplied as a secret. |
| `DVBFIXER_LEGACY_WORKSPACE_OWNER` | `alice` (example) | Owner for legacy data. |
| `KEY_MODELLER` | Optional secret | Enables licensed modeling after validation. |
| `DVBFIXER_MAX_CONCURRENT_PROCESSES` | `1` | Active child processes, 1–64. |
| `DVBFIXER_MAX_QUEUED_PROCESSES` | `1` | Waiting child processes, 1–256. |
| `DVBFIXER_GUI_MAX_UPLOAD_BYTES` | `104857600` | 100 MiB per import on `/data`. |
| `DVBFIXER_GUI_WORKSPACE_QUOTA_BYTES` | `5368709120` | 5 GiB per workspace on `/data`; `0` disables this quota there. |
| `DVBFIXER_MAX_OUTPUT_BYTES` | `10485760` | Captured process output limit, separate from file storage. |
| `DVBFIXER_TIMEOUT_MS` | `1800000` | Child process timeout, 30 minutes. |
| `DVBFIXER_SHUTDOWN_GRACE_MS` | `10000` | Server shutdown grace, 10 seconds. Allow longer in OneQ. |

Licensed Homology jobs default to one MODELLER worker. **CPU workers** accepts
1–8 per job. Parallel sampling can change scores and the selected structure.
Size CPU, memory and process limits for concurrent jobs and their workers.
`DVBFIXER_MAX_CONCURRENT_PROCESSES` controls independent jobs. The OneQ
Model and ZBS forms retain the single-worker default. The image and worker environment set
`OPENBLAS_NUM_THREADS`, `OMP_NUM_THREADS` and `OPENMM_CPU_THREADS` to `1`.
Keep the supplied `PATH`, `AMBERHOME`, `HOME`, `TMPDIR`, `XDG_CACHE_HOME`,
`PYTHONNOUSERSITE` and `PYTHONDONTWRITEBYTECODE` settings. The launcher and
runner manage `DVBFIXER_MODELLER_FILE`, `DVBFIXER_JOB_PROGRESS_FD` and
`DVBFIXER_JOB_TIMINGS` internally. Leave executable, argument and static
directory overrides unset.

### Optional server controls

| Variables | Default and use |
|---|---|
| `DVBFIXER_RATE_LIMIT_REQUESTS`, `DVBFIXER_RATE_LIMIT_WINDOW_MS`, `DVBFIXER_RATE_LIMIT_MAX_KEYS` | 120 requests per 60000 ms, 10000 tracked addresses. Check shared proxy traffic and probes. |
| `DVBFIXER_ACCESS_LOG`, `DVBFIXER_METRICS` | Off. Use `json` for stdout access logs and `prometheus` for protected `/api/metrics`. |
| `DVBFIXER_AUDIT_LOG`, `DVBFIXER_AUDIT_RETENTION_DAYS` | Off. `jsonl` enables daily files; 90 days by default, range 1–3650. Use persistent storage for retention. |
| `DVBFIXER_NAMING_MAX_SOURCE_BYTES`, `DVBFIXER_NAMING_MAX_REPORT_BYTES`, `DVBFIXER_NAMING_TIMEOUT_MS` | Naming API: 50 MiB source, 20 MiB report, 60000 ms. |
| `DVBFIXER_NAMING_FAILED_MAX_RUNS`, `DVBFIXER_NAMING_FAILED_MAX_AGE_HOURS` | Retain up to 20 failed naming runs per workspace for up to 168 hours at pruning. |
| `DVBFIXER_OS_RESOURCE_LIMITS_REQUIRED` | `0` by default. `1` requires the Linux resource preflight and all six settings below. |
| `DVBFIXER_OS_CPU_QUOTA_PERCENT`, `DVBFIXER_OS_MEMORY_MAX_BYTES`, `DVBFIXER_OS_MEMORY_SWAP_MAX_BYTES`, `DVBFIXER_OS_TASKS_MAX` | Maximum accepted CPU percentage, memory, swap and task count. |
| `DVBFIXER_OS_DATA_FILESYSTEM_MAX_BYTES`, `DVBFIXER_OS_TEMP_FILESYSTEM_MAX_BYTES` | Maximum accepted data and private temporary filesystem capacities. |

Set actual resource limits in OneQ. The preflight checks enforcement.
See [host requirements](../../docs/deployment.md) and [API settings](../../docs/api.md).

## 5. Force fields in the full image

| Tool | Available choices |
|---|---|
| Top | `amber19sb` (default, protein only), `amber` (Amber99SB-ILDN + Lipid21), `charmm` (CHARMM36 LJ-PME, July 2022). Use Prepare with standard atom naming first. |
| Prepare, Protonate, Minimize, Pull and ZBS | `auto` (default), `amber` / `amber19` (ff19SB), `amber14` (ff14SB), `amber+glycam` / `amber14+glycam` (Amber14 with GLYCAM), `amber+lipid` / `amber+nucleic` (Amber14-all with TIP3P), `charmm` / `charmm36` (CHARMM36), `charmm2024` (CHARMM36 2024). |
| Atom Names | Naming conventions only. Choosing a target does not install a topology bundle. |

Top uses three GROMACS directories packaged by the [Dockerfile](Dockerfile).
`amber` has a different meaning in Top and OpenMM. OpenMM steps accept
approved aliases only. Check the job log for automatic adjustments to the
requested field. The `tleap-reduce` preparation backend uses its own AMBER
parameters; ZBS still applies the OpenMM choice during minimization.
For a protein with glycans, nucleic acids and Lipid17 lipids, leave OpenMM
on `auto` and review **Force field selection and coverage** after the run.
Check for excluded residues even on a successful job. See the
[selection rules](../../docs/force-fields.md#auto-detection-rules).
The [server policy](../../gui/server/pilot.ts) controls both the GUI and job
admission. No environment variable adds topology bundles. The broader
[CLI matrix](../../docs/force-fields.md) includes options outside OneQ.

## 6. Verify the deployment

1. Check `GET /api/health` through the final HTTPS URL. Expect `status:
   ready`, `restricted: true`, `authenticationRequired: true` and a `cpu`
   object. Check `cpu.modeller` against your licensing choice.
   `temporaryStorage: true` appears only in disposable mode.
2. Sign in. Inspect the authenticated `/api/dvbfixer-spec` response in the
   browser Network panel. Under `minimize`, find `--ff` and its `options`.
   Check that unauthenticated requests to this endpoint return 401.
3. Upload a test PDB, run Diagnose, follow Job Monitor, download the result
   and test cancellation. A 202 response acknowledges submission only.
   Confirm another account cannot see the private workspace.
4. With `/data`, replace the Pod using the same volume and principal IDs.
   Reopen the project and compare the input and result with the downloads.
   Confirm the second account still lacks access. Test a backup restore on a
   separate volume before admitting users.

## 7. Troubleshooting and updates

| Symptom | Check |
|---|---|
| `MODELLER enabled` followed by a data directory error | License validation succeeded. Set the exact full-profile path without literal quotes or whitespace; check for duplicate environment entries. |
| `requires a dedicated mount` | Match the PVC mount and data root at `/data`. An ordinary image directory fails this check. |
| `EACCES` or `EROFS` | Verify writable mount mode and storage-side ownership or ACLs for UID 10001. A root-owned `0755` mount blocks writes. |
| Temporary storage warning | Check the effective data root. A PVC alone leaves the image default unchanged. |
| 401, 403 or hidden workspace | Check the token, principal ID, forwarded authorization, browser origin and workspace ACL. Unlisted users receive 404. |
| 413 or quota error | Check ingress limits, storage mode, explicit byte limits and workspace usage. |
| Job Monitor stalls | Check SSE buffering, proxy timeouts and shared rate limits. |
| Only Amber19SB appears | Check the full profile, authenticated spec and deployed digest, then reload the GUI. Older builds and the demo restrict Top to Amber19SB. |

For upgrades and rollback, stop new submissions, drain or cancel jobs,
snapshot the PVC and stop the old replica. Verify manifest compatibility
on a restored copy before starting the chosen digest. Repeat section 6.
Interrupted jobs do not resume. Investigate stale locks with the operator
before allowing another writer. See the [rollback checklist](README.md#operator-gates-and-rollback).
