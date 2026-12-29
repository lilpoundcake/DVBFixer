# DVBFixer on OneQ

Choose one Linux/amd64 CPU image per application. Use a private deployment
for trusted users. Review [inventory and licensing](INVENTORY.md) before
building, especially for Full and CLI. For other installation choices see
[profiles](../../docs/profiles.md).

| Build `PROFILE` | Interface | Storage and identity |
|---|---|---|
| `full` (default) | [Full web GUI](DEPLOYMENT.md), full CPU stack | Temporary `/tmp/dvbfixer` by default; dedicated `/data` PVC for persistence. Individual bearer tokens or, on persistent storage only, password accounts and [administration](../../docs/administration/README.md). |
| `demo` | [Demo web GUI](#demo), smaller CPU stack | Disposable `/tmp/dvbfixer` only; individual bearer tokens. |
| `cli` | [Terminal or one command](CLI.md), full CPU stack | Working directory `/data`; platform controls access. No HTTP service. |

Use the repository root as the build context. In the OneQ editor set
`ARG PROFILE=full`, `demo` or `cli` near the top of the [Dockerfile](Dockerfile).
Leave target, entrypoint and startup command unset. For local builds pass
`--build-arg PROFILE=…`; explicit `--target full`, `--target demo` or
`--target cli` takes precedence. Changing a server environment variable
cannot switch images.

The pinned base images use `mirror.gcr.io`. If the builder cannot reach a
mirror entry, override `NODE_IMAGE`, `PYTHON_IMAGE` or `MAMBA_IMAGE` with
the corresponding `docker.io` reference, keeping the repository path and
SHA-256 digest. See [build diagnostics](ACCEPTANCE.md#slow-or-interrupted-exports).

Run the [local and target acceptance checks](ACCEPTANCE.md) for your image.
Only the authorized operator should publish via reviewed private CI. Record
the source commit, profile and registry digest together. Deploy by digest,
with one replica and no overlap. Use the [backup and upgrade procedure](UPGRADE.md)
before changing an existing installation.

## Demo

1. Build with `PROFILE=demo`. The image defaults to
   `DVBFIXER_SERVER_PROFILE=oneq-demo` and
   `DVBFIXER_GUI_DATA_DIR=/tmp/dvbfixer`. Start with
   [demo.env.example](demo.env.example), replacing the owner. Remove inherited
   volume settings and detach any data PVC without deleting the claim.
2. Follow the [web ingress setup](DEPLOYMENT.md#2-configure-oneq) and
   [bearer setup](DEPLOYMENT.md#bearer-accounts-legacy-mode-and-disposable-sessions).
   Supply the principal secret separately, set the exact HTTPS browser origin
   and deny outbound traffic. Omit password bootstrap and MODELLER settings.
3. Give UID 10001 a private, bounded, writable `/tmp`. The service creates
   `/tmp/dvbfixer` privately and rejects symlinks, foreign ownership and
   group/other access. Limits are at most 1 MiB per upload and 16 MiB per
   workspace. Enforce total disk limits separately. The example timeout is
   60 seconds; use small disposable PDBs.
4. Verify `profile: oneq-demo`, `restricted: true`, `authenticationRequired:
   true` and `temporaryStorage: true` at `GET /api/health`. Check the warning
   after sign-in. Download results promptly. Workspaces, history and local
   logs can disappear on restart. A Kubernetes `emptyDir` can survive a
   container restart; replace the Pod to discard it.

### Demo tools

| Group | Tools and limits |
|---|---|
| Structure preparation | `split` (empirical), `renumber` (SEQRES), `altlocs`, `prepare` (legacy, PROPKA, standard names by default) |
| Refinement | `minimize` (CPU, no solvent), `protonate` (legacy, PROPKA) |
| Utilities | `diagnose` (Python), `rename`, `atom-names`, `conect`, `puppet`, `pull` (one atom pair on a prepared PDB), `doctor` |
| Topology | `top` (Amber19SB only); prepare with standard names, then download `.top`, all `.itp` files and `conf.pdb` together |
| Glycans | `convert`, `transplant` (visible donor and optional graft in the same workspace; supply a selection if omitting the graft) |
| Pipeline | `zbs` skips modeling; optional CPU minimization without solvent |

Prepare, Protonate and ZBS disable Reduce. Use pH 0–14 and 1–1000 iterations
where offered. The service restricts inputs and flags, excludes batch paths
and arbitrary executables, and accepts local PDB imports only. Doctor may
report missing dependencies. See [Full capabilities](DEPLOYMENT.md#full-web-tools)
for larger workflows.
