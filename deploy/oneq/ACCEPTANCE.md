# OneQ acceptance checklist

Record each result with the date, commit, image digest, profile, storage and
authentication modes, host architecture, limits and redacted logs. Mark
skipped or blocked checks explicitly. Keep local Docker results separate
from checks run through the final OneQ URL or terminal.

## Local images

Use the repository root, Docker BuildKit, Python 3.11+ with assertions enabled,
and an amd64 runtime or working emulation. Review [licensing](INVENTORY.md)
first. Run the lines for each image you intend to deploy.

```sh
git rev-parse HEAD
docker build --platform linux/amd64 --build-arg PROFILE=demo -f deploy/oneq/Dockerfile -t dvbfixer:oneq-demo .
python3 deploy/oneq/smoke.py

docker build --platform linux/amd64 --build-arg PROFILE=full -f deploy/oneq/Dockerfile -t dvbfixer:oneq-full .
python3 deploy/oneq/smoke.py --full
python3 deploy/oneq/smoke.py --full --persistent

docker build --platform linux/amd64 --build-arg PROFILE=cli -f deploy/oneq/Dockerfile -t dvbfixer:oneq-cli .
python3 deploy/oneq/cli-smoke.py dvbfixer:oneq-cli
```

- [Web smoke](smoke.py) defaults to Demo (`--demo`, `dvbfixer:oneq-demo`).
  `--full` selects unlicensed Full (`dvbfixer:oneq-full`). An optional
  positional image overrides the tag only. Both default to temporary storage.
  `--persistent` requires `--full` and creates a disposable Docker volume.
  This bearer smoke runs as `10001:0`. Verify production PVC access separately
  under the deployed `10001:10001` identity.
  The tests use loopback and generated bearer credentials. Check authentication,
  ACLs, inventory, job results, SSE, rejection, cancellation and replacement.
  Small fixtures and short minimizations give limited workload coverage.
- [CLI smoke](cli-smoke.py) checks UID, working directory, absence of the web
  runtime, help, clean stop, one-shot Diagnose and invalid-command exit status.
  It writes a JSON report to a disposable Docker volume and reads it back
  read-only in a fresh container, checking the 660-atom count. See [CLI](CLI.md)
  for interactive use.

For browser tests install Chrome and make `playwright-core` available to
Node 22+ on the host. `--browser` checks account switching and client recovery
from a simulated 401. Check actual server session expiry separately.
The separate [admin test](admin-smoke.cjs) uses a fresh volume,
password bootstrap and container replacement. Run both in addition to
the applicable web smoke.

```sh
python3 deploy/oneq/smoke.py --full --browser
node deploy/oneq/admin-smoke.cjs dvbfixer:oneq-full
```

### Builder checks

On ARM64, check for `Building GUI on linux/arm64` and Node `arm64` on web
builds, and `Preparing amd64 wheels on linux/arm64` for Demo. Build tools
run natively; verify the final image on linux/amd64. Keep the Dockerfile
and its [ignore file](Dockerfile.dockerignore) together. If CI passes the
Dockerfile via stdin, test the root `.dockerignore` fallback:

```sh
docker build --platform linux/amd64 --build-arg PROFILE=demo -f - -t dvbfixer:oneq-demo . < deploy/oneq/Dockerfile
```

If CI filters the checkout, prepare a tracked context from the reviewed
commit in a full checkout (Bash, Demo example):

```bash
set -o pipefail
git archive HEAD LICENSE THIRD_PARTY_NOTICES src/dvbfixer FF/amber19sb.ff \
  deploy/oneq/Dockerfile deploy/oneq/OpenMM-Licenses.txt \
  gui/package.json gui/package-lock.json 'gui/tsconfig*.json' \
  gui/openapi.json gui/index.html gui/vite.config.ts \
  gui/scripts gui/src gui/public gui/server |
  docker build --target demo --platform linux/amd64 -f deploy/oneq/Dockerfile -t dvbfixer:oneq-demo -
```

### Slow or interrupted exports

Capture the builder's elapsed time, exit status, termination reason and
`--progress=plain` log. An incomplete `exporting layers` line identifies the
last reported phase. Check the worker and registry events before attributing
it to a timeout. The CPU lock is explicit: the micromamba step downloads,
verifies, extracts and links packages. A base-image mirror does not cache
these packages.

- Check the job deadline and cancellation events, worker memory peak and OOM
  events, and free space and inodes on the **builder** filesystem. On a
  self-managed builder, use `docker buildx du` to inspect cache usage.
  Avoid clearing shared caches as a routine retry.
- Compare the same commit with a warm cache. Check for `CACHED` on the CPU
  install and verify whether the worker persists BuildKit state across jobs.
  On ephemeral CI, use an approved private cache with `--cache-from` and
  `--cache-to` if available. Check access and licensing before exporting cache.
- Record `docker history --no-trunc IMAGE` after a successful local build.
  Separate compression and local image loading from registry transfer time.
  Check registry quotas, upload errors and proxy timeouts for remote exports.
  When using Buildx with a registry exporter, `compression=gzip,compression-level=1`
  trades a larger transfer for less compression work. The Dockerfile cannot
  set the exporter's compression or the job deadline.

## Target host

Keep user access closed until the applicable checks pass.

1. Confirm the approved OneQ Application, authorized private registry, digest,
   secret injection, identity policy and one non-overlapping replica. For web
   deployments verify private HTTPS, inaccessible direct port, forwarded
   Authorization, exact origin, cookies, unbuffered SSE, proxy timeouts and
   shared rate limits including probes. If SSO is required, obtain an approved
   principal mapping first. Never trust browser-supplied identity headers.
2. Verify non-root operation, read-only root, CPU, memory, swap, task count,
   temporary and data capacity limits, termination and child cleanup under
   representative load. Preserve required [resource checks](DEPLOYMENT.md#optional-server-controls).
   Block rollout if enforcement cannot be demonstrated. Verify
   [monitoring](DEPLOYMENT.md#monitoring) and alerts.
3. **Web:** verify [Full health and authentication](DEPLOYMENT.md#6-verify-the-deployment)
   or [Demo health](README.md#demo). Use two accounts to test upload, Diagnose,
   Renumber, SSE, download, sharing, reader write denial (403), and private
   workspace concealment (404). Verify cancellation and queue exhaustion.
   For password mode test reset, sign-out, revocation and administrator access.
   Check any licensed operations separately with authorized credentials.
4. **Web admission:** on `POST /api/v1/workspaces/{id}/jobs`, a malformed
   payload can return 400. A schema-valid disallowed operation, such as a
   custom Top `--ff-dir`, returns 422 with `error.code=PILOT_OPERATION_DENIED`
   before reservation. Confirm no job appeared. Follow a 202 to terminal
   status; a child queue can fill after submission. Diagnose findings can
   publish a report with exit 1. Genuine failures may retain diagnostics
   without a primary output.
5. **CLI:** verify terminal permissions, no HTTP route, trusted-user isolation,
   read-only input access, command exit status and output readback after
   replacement with the same dedicated volume.
6. **Storage:** for persistent Full verify directory renames, atomic replacement,
   locking and durable sync on the actual storage class. Replace the Pod,
   compare input and output checksums and verify ownership, ACLs and accounts.
   Rehearse [restore and rollback](UPGRADE.md). For temporary web deployments
   check the warning and a clean start with fresh scratch space.

## Historical local evidence

Earlier Docker Desktop tests used Apple Silicon with amd64 emulation. The
2026-12-22 record (base `5388b975df466d93ba04a51c398707b762725d64`)
reported 521 GUI tests, small Diagnose/Renumber jobs, ACL, SSE, shutdown,
replacement and Chrome checks. On 2026-12-23 native builder stages resolved
observed QEMU failures during npm (133) and pip (139); a fresh stdin build
and local HTTP checks passed. Subsequent records reported 522 and then 525
GUI tests, Demo warning and Prepare checks, and short jobs on a five-residue
1FR2 fragment. Separate local component and trajectory experiments used
synthetic files outside the Demo upload policy.

The original log is available with
`git show db9aaeec407a4a9cbbfca41c7479c257d39e2b9d:deploy/oneq/README.md`.
Those results apply to earlier revisions. They establish neither current
image acceptance nor OneQ builder, registry, HTTPS/SSO, licensed execution,
CephFS durability, backup recovery, load or resource enforcement.
