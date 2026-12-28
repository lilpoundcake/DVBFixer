# OneQ closed pilot — DVBFixer 0.12.0

Local container candidate only. One Linux/amd64 replica, CPU, trusted pilot
users and ordinary low-risk PDBs. No platform manifest or registry publication.
Keep the Node port private. The application version is 0.12.0; record
`git rev-parse HEAD` and the registry digest together in the operator release log.

## Select a profile

In the OneQ Dockerfile editor, change `ARG PROFILE=full` near the top of
`deploy/oneq/Dockerfile` and click **Deploy**. Use the repository root as the
build context. Leave the build target unset. The choice applies at build time.

| PROFILE | Runtime |
|---|---|
| `full` (default) | Web GUI and full CPU environment |
| `demo` | Web GUI with a smaller CPU environment |
| `cli` | Full CPU environment, terminal only |

For local builds, `--target cli`, `--target demo` and `--target full` also
work and take precedence over `PROFILE`.

## CLI

Set `ARG PROFILE=cli`. Leave the startup command empty and disable HTTP
ingress and HTTP probes. Open the deployed container's terminal and run
`dvbfixer --help`. Mount writable storage at `/data` for files that must
survive replacement (UID/GID 10001:10001). Provide private writable `/tmp`.
CLI has no Web GUI, workspace ACLs or HTTP authentication. Restrict terminal
access to trusted users: everyone with shell access can read runtime secrets.

```sh
docker build --platform linux/amd64 --build-arg PROFILE=cli \
  -f deploy/oneq/Dockerfile -t dvbfixer:oneq-cli .
python3 deploy/oneq/cli-smoke.py dvbfixer:oneq-cli

# Interactive deployment
docker run -d --name oneq-cli -v "$PWD:/data" dvbfixer:oneq-cli
docker exec -it oneq-cli sh
# In the shell: dvbfixer diagnose input.pdb
# After exiting the shell: docker stop oneq-cli

# One command, with the CLI's exit status
docker run --rm -v "$PWD:/data" dvbfixer:oneq-cli diagnose input.pdb
```

The Full licensing requirements below also apply to CLI. Supply optional
`KEY_MODELLER` via runtime secrets only. Each `dvbfixer` invocation validates
the supplied key and removes its temporary license file on normal exit.

## Full CPU image (default profile)

Start with the [OneQ deployment guide](DEPLOYMENT.md) for environment
variables, secrets, storage, force fields, verification and troubleshooting.

```sh
docker build --platform linux/amd64 -t dvbfixer:oneq-full -f deploy/oneq/Dockerfile .
python3 deploy/oneq/smoke.py --full dvbfixer:oneq-full
python3 deploy/oneq/smoke.py --full --persistent dvbfixer:oneq-full
```

Use the repository root as the build context, including `deploy/oneq/cpu-start.py`
and `deploy/oneq/cpu-linux-64.lock`. Keep the demo's private HTTPS ingress,
exact CORS origin, individual principal secret and one replica. Set
`DVBFIXER_SERVER_PROFILE=oneq-full`. Both modes need isolated, writable,
ephemeral `/tmp` for runtime secrets and scratch files.

| `DVBFIXER_GUI_DATA_DIR` | Storage | Upload / workspace |
|---|---|---|
| `/data` | Dedicated writable PVC, as in `full.env.example` | Defaults: 100 MiB / 5 GiB |
| `/tmp/dvbfixer` | Temporary, image default | Caps: 1 MiB / 16 MiB |

Mount the PVC at exactly `/data` and grant the service UID 10001 read,
write and directory traversal access. Startup checks the mount and probes
creation, rename, readback and cleanup. An inaccessible or missing mount
stops startup. Only temporary sessions display the temporary-storage banner.
Before switching from temporary storage, download your files; the service
does not copy temporary workspaces to the PVC. Keep principal IDs stable
across replacements so workspace ownership and ACLs continue to match.

`DVBFIXER_GUI_MAX_UPLOAD_BYTES` and `DVBFIXER_GUI_WORKSPACE_QUOTA_BYTES`
override the persistent defaults in bytes. Replace any smaller values left
from the demo. Check the ingress request size limit separately. Test the
actual volume by reopening an uploaded file and a job result after replacing
the Pod. The local persistent smoke uses a disposable Docker volume.

Start with 4 CPUs and 8 GiB RAM for evaluation; size disk, memory, time and
quotas from observed jobs. The example uses one concurrent worker.

**Optional MODELLER:** inject `KEY_MODELLER` as a runtime environment variable
from OneQ Secrets. Never put its value in the build context, Docker arguments,
an env file, or source control. The key applies to the whole service, including
all authenticated users. Confirm the right to install and host MODELLER for
those users before building or running this private image. No redistribution
permission follows from a working key. Do not publish without separate review.
The entrypoint removes the variable before starting Node and checks MODELLER
10.8 with suppressed output. An accepted key lives in a mode-0600 file in a
private mode-0700 directory under `/tmp`; protect that volume and the container
runtime configuration. Replace the Pod and discard its temporary storage on
rotation. Missing or rejected keys leave Model and Homology modeling disabled
and force ZBS to skip modeling. No valid license was used in the unlicensed smoke.

The full profile adds FASTA MSA (MAFFT, MUSCLE 5, Clustal Omega), Homology
alignment and Biopython structural fitting, CIF/mmCIF uploads, ANARCI/HMMER
numbering, Reduce, Probe, the `tleap-reduce` preparation option, and ligand
parameterization (GAFF2 with BCC or PySCF RESP; molecule name defaults to `LIG`).
The command list includes Cluster, SALIGN, Component Info and Reconstruct
Component. Supply a workspace CCD CIF for component commands. Online CCD
lookup is disabled. MODELLER validation enables the Model and Homology
commands and the MODELLER engine in SALIGN. The Homology panel remains
available for alignment without a license.

Prepare uses the CLI default `gromacs` for new forms. Choose `standard`
explicitly when preparing input for Top. Saved naming choices are preserved.
OneQ Full accepts arbitrary file extensions and extensionless files in the
workspace. Import files or drop files to store them. Unknown formats download
as attachments. Tool-specific input formats, size limits and quotas still apply.
The optional **Fetch from PDB** action needs outbound HTTPS to `files.rcsb.org`
and uses the same upload limit. Pilot and demo retain local imports only.
`top` defaults to Amber19SB and also offers Amber99SB-ILDN/Lipid21 and
CHARMM36 LJ-PME. Include all three tracked `FF/*.ff` directories in the
full build context. See [force field choices](DEPLOYMENT.md#5-force-fields-in-the-full-image).
Minimization uses CPU without solvent. No diffusion weights, GPU, external
GROMACS executable or PSI4 environment. Model and ZBS use MODELLER only
when authorized and validated. No change to desktop defaults.

The Full forms show the CLI spelling next to each setting. Expand **OneQ
limits and server-managed options** to see which paths, runtimes or settings
are fixed. Renumber, Model and ZBS can select a FASTA from the workspace.
Model also supports pasted sequences when no FASTA file is selected.
Use commas for repeated fields, except Diagnose `--scope-boundary`, which
uses semicolons between pairs (for example `A:1,A:2;B:5,B:6`).
ZBS dry runs return a text plan. Model and ZBS allow 1–4 MODELLER workers
and 1–10 candidates per count field. The CLI checks combinations.

Minimize exposes 19 controls, including OpenMM CPU or Reference, named force
fields, restraint constants, hydrogen rebuilding, connectivity inference,
Open Babel refinement and verbose logging. Select a visible `.dat` from the
same workspace or leave Auto to use the adjacent sidecar. Both iteration
counts are limited to 1–1000. Custom XML paths and solvent boxes are disabled.
MODELLER defaults to one worker. Licensed Homology jobs can select up to
eight local workers. See [CPU settings](DEPLOYMENT.md#4-environment-reference).

The Linux-64 explicit lock uses SHA-256 package digests, Python 3.12,
NumPy 1.26 and Biopython 1.85. It pins OpenFF Toolkit Base 0.18.1 with
its matching constraint and XML dependencies; newer 0.19.1 pip metadata
requires extra NAGL packages. Micromamba links on the native builder without
executing target Python. The two skipped post-link scripts print MPI guidance
and initialize MODELLER licensing, handled here at runtime. CPU OpenMM and
Open Babel come from wheels. Review `/app/cpu-linux-64.lock`,
`wheel-inventory.txt`, `library-inventory.txt`, `os-inventory.txt` and
`node-inventory.json` inside the image. Keep the corresponding sources,
licenses and notices for all components as required by their terms.

## Temporary demo without a PVC (`feat/oneq-demo`)

Use `--target demo` on the full branch for the earlier image and a separate test Application with one replica.
The image still defaults to the persistent pilot. Override **both** variables:

```dotenv
DVBFIXER_SERVER_PROFILE=oneq-demo
DVBFIXER_GUI_DATA_DIR=/tmp/dvbfixer
```

See `demo.env.example` for local example values. Keep the existing individual
principal secret, owner and HTTPS ingress settings. For TLS termination at
the ingress, set `DVBFIXER_CORS_ALLOWED_ORIGINS` to a JSON array containing
the exact browser origin, e.g. `["https://demo.example.org"]` (no trailing
slash). Disconnect the data PVC
from the demo; do not delete the claim. Provide writable, size-limited
ephemeral `/tmp` (e.g. 64 MiB tmpfs locally or a bounded Kubernetes emptyDir
with appropriate resource limits). No PVC or dedicated mount is required.
`/tmp/dvbfixer` is created privately by the service; symlinks, another owner
and group/other access are rejected. Demo limits are 1 MiB per upload and
16 MiB logical bytes per workspace, or lower configured limits. They do
not bound total disk usage. Leave OS enforcement settings intact.

Use disposable PDBs only. Check `temporaryStorage: true` and `restricted: true`
on `/api/health` and the warning after sign-in. Download outputs immediately.
Workspaces, job history and local logs may disappear on restart. Kubernetes
emptyDir can survive container restarts within a Pod; replace the Pod to
discard it. There is no automatic fallback or data migration between profiles.
This test cannot establish CephFS readiness or durable audit retention.

```sh
docker build --target demo --platform linux/amd64 -f deploy/oneq/Dockerfile -t dvbfixer:oneq-demo .
python3 deploy/oneq/smoke.py --demo dvbfixer:oneq-demo
python3 deploy/oneq/smoke.py dvbfixer:oneq-demo
```

Local checks on 2026-12-23: both smoke modes passed, including replacement
with a fresh tmpfs in demo and persistence in pilot. Chrome login, warning
and Renumber tab passed with UID 10001 and GID 0. GUI: 522 tests passed.

### Expanded CPU demo

The authenticated demo exposes these 17 tools through the DVBFixer group
menu. The persistent pilot retains its two-command policy. Use small test
structures and download results before replacing the Pod.

| Group | Tools | Demo constraints |
|---|---|---|
| Structure preparation | `split`, `renumber`, `altlocs`, `prepare` | Empirical split, SEQRES numbering, reviewed alternate states, legacy preparation with PROPKA. Prepare defaults to standard atom names. |
| Refinement | `minimize`, `protonate` | CPU minimization without solvent; legacy protonation with PROPKA. |
| Utilities | `diagnose`, `rename`, `atom-names`, `conect`, `puppet`, `pull`, `doctor` | Python diagnostics, one atom pair for Pull on a prepared PDB, local environment report. |
| Topology & chemistry | `top` | Amber19SB only. Run Prepare with standard names first. Download the `.top`, all `.itp` files and `conf.pdb` together. |
| Glycans | `convert`, `transplant` | Donor and optional graft must be visible PDBs in the same workspace. Supply a selection when omitting the graft. |
| Pipeline | `zbs` | Always skips modeling; CPU, no solvent, optional minimization. |

`prepare`, `protonate` and `zbs` disable Reduce. No AmberTools, GAFF2,
MODELLER, MSA engines, GPU, weights or external network lookups are provisioned.
Use pH 0–14 and 1–1000 iterations where offered. The API rejects unlisted
flags, batch paths and arbitrary executables. Naming and Altlocs use their
existing workspace endpoints with the same isolated child environment.
`doctor` can report absent optional and Standard dependencies.

Additional CLI-only checks in the image used `component-info` and
`reconstruct-component` with a synthetic local CCD from
`tests/test_ccd_component_reconstruction.py`, and `cluster` with a three-frame
XTC repeating `tests/fixtures/hinge_CH3_glycosylated.pdb`. These file types
remain outside demo uploads. For CLI use override the image entrypoint with
`dvbfixer` and supply local files and a writable output directory.

Local acceptance: 525 GUI tests, a Chrome Prepare tab check, and both HTTP
smoke profiles. The expanded smoke uses a five-residue 1FR2 fragment and
short minimizations; larger workloads still require target-host resource
testing. CPU commands may exceed the demo's 60-second timeout or 16 MiB
workspace quota. Roll back by restoring the previous image digest and
demo settings after downloading results. No workspace migration is needed.

## Local verification

From the clean pilot worktree with Docker, Python 3.11+ and Node ≥22:

```sh
docker build --target demo -f deploy/oneq/Dockerfile -t dvbfixer:oneq-local .
python3 deploy/oneq/smoke.py
docker run --rm --pull=never --network=none --entrypoint dvbfixer dvbfixer:oneq-local doctor --format json
docker run --rm --pull=never --network=none --entrypoint cat dvbfixer:oneq-local python-inventory.txt node-inventory.json os-inventory.txt
```

On ARM builders add `--platform linux/amd64` to `docker build` to match
the runtime manifest. The web stage uses BuildKit's `BUILDPLATFORM` so
Node/V8 and npm run natively. Check `Building GUI on linux/arm64` and
`arm64` in the build log on an ARM64 worker. A separate target stage supplies
the x64 Node binary. The Python builder also runs natively and prints
`Preparing amd64 wheels on linux/arm64` on ARM64. It builds PDBFixer's
pure Python wheel and installs CPython 3.12 x86-64 or portable wheels into
a staging directory. No target stage runs commands during the build.
Run `smoke.py` on an amd64 host or one with working amd64 emulation:
the finished image still requires linux/amd64. The smoke checks the actual
imports, `pip check`, inventories and both runtimes before starting HTTP tests.

Use the repository root as the build context. Both Dockerfiles have their
own ignore files. The root `.dockerignore` includes the required files for
both builds when CI passes Dockerfile contents through stdin or renames the
file. Test this fallback from the repository root:

```sh
docker build --target demo -f - -t dvbfixer:oneq-local . < deploy/oneq/Dockerfile
```

If CI filters the checkout before Docker runs, use this explicit archive
from a full checkout (Bash):

```bash
set -o pipefail
git archive HEAD LICENSE THIRD_PARTY_NOTICES src/dvbfixer FF/amber19sb.ff \
  deploy/oneq/Dockerfile deploy/oneq/OpenMM-Licenses.txt \
  gui/package.json gui/package-lock.json 'gui/tsconfig*.json' \
  gui/openapi.json gui/index.html gui/vite.config.ts \
  gui/scripts gui/src gui/public gui/server |
  docker build --target demo --platform linux/amd64 -f deploy/oneq/Dockerfile -t dvbfixer:oneq-local -
```

The smoke creates and deletes a unique test volume and containers, publishes
on a random loopback port, and generates two in-memory test credentials.
It exercises actual CLI work, including a deliberately invalid PDB. The
health endpoint checks directory access; startup CLI preflight checks version.
Doctor inventories optional components; expect unavailable backends.

For an interactive local test provision a **fresh** volume. Supply
`DVBFIXER_AUTH_PRINCIPALS` from a secret manager in the caller environment.
Its JSON shape is `{"version":1,"principals":[{"id":"alice","tokenSha256":"<64 lowercase hex characters>"}]}`.
Use one unique, randomly generated 32-byte bearer token per person, encoded
as 43 unpadded base64url characters. Hash the ASCII token with SHA-256.
Deliver tokens privately. Never paste them into commands, URLs or tracked
files. Set `DVBFIXER_LEGACY_WORKSPACE_OWNER` to a configured principal.

```sh
docker volume create oneq-local-new
docker run --rm --pull=never --name oneq-local --read-only \
  --env-file deploy/oneq/pilot.env.example -e DVBFIXER_AUTH_PRINCIPALS \
  --cap-drop ALL --security-opt no-new-privileges \
  --cpus=1 --memory=1g --pids-limit=128 \
  --tmpfs /tmp:rw,noexec,nosuid,size=64m,mode=1777 \
  -v oneq-local-new:/data -p 127.0.0.1:5173:5173 dvbfixer:oneq-local
```

Use `http://127.0.0.1:5173` locally. Create a workspace, import one PDB,
select **DVBFixer** → `diagnose` (text or JSON) or `renumber` (`seqres`),
then download the report or PDB from Workspace. Stop via `docker stop
--time 30 oneq-local`. All limits and times here are local examples.
The named volume has **no verified hard disk quota**. Never reuse Desktop data.

## Contract and configuration

`pilot.env.example` lists local listener, explicit remote-binding consent,
data root, queue/concurrency, upload, logical workspace quota, captured output,
timeout and shutdown grace settings. `DVBFIXER_SERVER_PROFILE=oneq-pilot`
requires authenticated principals even on loopback. `GET /api/health` exposes
`restricted: true`. Verify it before routing users. Set `DVBFIXER_GUI_DATA_DIR`
to the exact dedicated Linux volume mount path, either `/data` (default) or
`/data/dvbfixer`. For the latter, set both the container mount path and
`DVBFIXER_GUI_DATA_DIR=/data/dvbfixer`. A directory inside a parent mount
does not qualify. The mounted filesystem must allow writes by UID 10001;
changing the mount path alone does not grant access. Startup checks mountinfo and probes
creation and rename before workspace initialization. The image creates `/data`
with UID/GID 10001. A mounted PVC hides that directory; a CephFS volume with
root owner and mode 0755 needs an ACL or storage-side ownership adjustment.
Keep static `/app/dist`
read-only. HOME, TMPDIR and cache use the bounded `/tmp`. No installation or
network fetch at startup. Deny external egress.

For `oneq-pilot`, the authenticated spec and managed job admission share a command allowlist.
POST `/api/v1/workspaces/{id}/jobs` accepts one visible workspace-relative
PDB in `inputFile` or `inputs.input` (duplicates must agree). `values` may
select `--format` text/json for diagnose or `--scheme` seqres for renumber.
Inert UI defaults are removed. A schema-valid unsupported operation returns
422 `error.code=PILOT_OPERATION_DENIED` before reservation. Invalid wire
payloads retain 400. Non-PDB imports return 422 and reveal returns 403
(`error=PILOT_OPERATION_DENIED`). Homology/MSA, Naming, Altlocs and
`/api/v1/openapi.json` are unregistered (404). List, detail, events and
DELETE retain their paths. Unauthenticated requests receive 401; inaccessible
workspaces are concealed with 404. A full child queue can produce a failed
managed job after 202. Check terminal status. Findings with exit 1 publish
the completed Python report; genuine failures have no primary output.
Run summaries and diagnostic archives may remain. Interrupted jobs do not resume.

## Inventory and review

The image includes DVBFixer sources and client (BSD-3-Clause), Node 22.24.0
(MIT plus bundled notices), connect 3.7.0, serve-static 2.2.1 and TypeBox
0.34.52 (MIT), Python 3.12.16 (PSF), NumPy 2.2.6 and SciPy 1.15.3 (BSD plus
bundled libraries), Biopython 1.85 (Biopython/BSD), OpenMM 8.4.0 (MIT
CPU/Reference; OpenCL plugins removed), PDBFixer 1.12.0 (MIT), pip 25.0.1, setuptools 80.9.0 and wheel
0.45.1. The expanded image also includes PROPKA 3.5.1, Gemmi 0.7.5,
Open Babel wheel 3.1.1.23, RDKit 2025.9.6, Pillow 12.2.0, MDAnalysis 2.10.0,
Plotly 6.5.0 and the unmodified Amber19SB bundle. See `python-inventory.txt`
for resolved transitive dependencies. Bookworm X11 libraries needed by
Open Babel plugins are extracted separately with their copyright files;
see `/app/library-inventory.txt` in addition to the base OS inventory.
Review GPL and corresponding-source obligations, particularly Open Babel
and MDAnalysis, before distributing the image. This is a closed local test
build. Probe, MODELLER, MSA executables and model weights
are excluded. Inspect `/app/{LICENSE,GUI-LICENSE,NODE-LICENSE,THIRD_PARTY_NOTICES}`,
`client-notices.tar.gz`, installed package notices, `/usr/share/doc` and
the inventories above. `OpenMM-Licenses.txt` is from OpenMM commit
`47684368dbbe4185d068be77d32a962059cfc37c`, `docs-source/licenses/Licenses.txt`.
The archive includes build dependency notices too.
Review redistribution obligations, bundled binaries and transitive licenses
before publication. The repository notice index includes other profiles.

## Operator gates and rollback

1. Obtain the reference OneQ Application, authorized registry path, secret
   injection method, dedicated internal HTTPS hostname and identity policy.
   If SSO is required, stop for a separate approved principal mapping.
   Never share tokens or trust browser identity headers. Verify Authorization,
   SSE streaming without buffering, exact `DVBFIXER_CORS_ALLOWED_ORIGINS`
   for TLS termination/Host rewriting and shared-proxy rate limits including probes.
2. Verify a fresh persistent volume, atomic replacement, directory renames,
   locking and stable storage across replacement. Prove real data and temporary
   capacity limits, read-only root, CPU, memory, swap, PID and termination
   enforcement under load. Preserve `DVBFIXER_OS_RESOURCE_LIMITS_REQUIRED`
   and all associated checks where required. The local example uses the
   existing optional default. If the platform cannot satisfy the existing
   deployment checks, block rollout pending an approved equivalent container
   contract and tested enforcement. See [deployment](../../docs/deployment.md).
3. Only the owner/operator publishes via internal CI after review. Deploy by
   digest, one replica, no autoscaling or overlapping revisions. Check two
   accounts through the final URL: upload, both jobs, SSE, downloads, ACL,
   denial, cancellation, exhaustion, process cleanup and container replacement.
   Rehearse backup and restore to a separate test volume. Keep access closed
   until identity, limits and storage have passed.
4. To update or roll back, close ingress to new jobs, drain or cancel active
   jobs, snapshot data, stop the old revision and verify no remaining writers.
   Check manifest compatibility with the chosen digest using a restored copy.
   Start only that digest, repeat smoke and verify IDs, original files and
   outputs. A crash with a changed hostname may leave locks whose owner
   cannot be verified. Stop for operator recovery; never automatically remove
   foreign locks. Reopen only after checks pass.

## Local acceptance log — 2026-12-22

Base `5388b975df466d93ba04a51c398707b762725d64`. Docker Desktop on Apple
Silicon, Linux/amd64 emulation. No registry or OneQ access was used.

| Check | Result |
|---|---|
| GUI `npm ci --no-audit`, `npm run check:openapi`, `npm run typecheck`, `npm test -- --run`, `npm run build` | Passed; 521 tests across 75 files and standalone smoke. Vite warned about the large client chunk. |
| `python3 scripts/check_agent_docs.py`, `python3 scripts/check_versions.py`, `git diff --check` | Passed, version unchanged |
| Docker build with `--platform linux/amd64` | Passed. BuildKit warns about the intentionally fixed architecture. The initial peer dependency conflict was resolved by matching the repository's `legacy-peer-deps` setting. |
| Container inventory and `doctor --format json` with networking disabled | Passed; OpenMM Reference/CPU and usable PDBFixer. Optional executables absent. |
| HTTP smoke on final image | Passed: dedicated mount checks, non-root, ACL and authentication, restricted operations, upload and queue limits, active rename refusal, SSE and GET, cancellation, SIGTERM, replacement, ID-directory migration, unchanged PDB and downloaded outputs, lock reuse. |
| Actual managed science | Synthetic two-residue PDB: JSON/text exit 1 findings published, Python steric engine confirmed in the declared `-o` file, malformed coordinates exit 2 failed, SEQRES 8/9 → 1/2. |
| Local headless Chrome spot check | Sign-in, Renumber tab, default panel layout and Add panel menu passed. HTTP smoke covers the scientific jobs. |
| OneQ and owner gates above | Open. No target-host load, backup/restore, HTTPS/SSO, registry digest or rollout evidence. |

Changed files: `git diff --name-only 5388b975df466d93ba04a51c398707b762725d64 HEAD`.
The shared CLI and generated OpenAPI/argparse artifacts are unchanged.

### Cross-build check — 2026-12-23

The reported `npm ci` exit 133 was a V8 executable-memory failure under
BuildKit QEMU. With the native web stage, the local stdin build logged
`linux/arm64` and Node `arm64` during npm installation. The resulting
linux/amd64 image ran Node 22.24.0 x64 and Python x86_64. No ELF binaries
were found among 1,234 runtime `node_modules` files. Docker build checks
and the full local HTTP smoke passed. The OneQ builder remains unverified.

After the subsequent QEMU exit 139 during `pip install`, both build stages
were tested natively on ARM64 with `--no-cache --platform linux/amd64` and
Dockerfile input via stdin. The resulting image passed the runtime inventory
and import checks and the complete HTTP smoke. Doctor reported CPU and
Reference only, with usable PDBFixer resources. Confirm the runtime host
supports amd64 separately before deployment.
