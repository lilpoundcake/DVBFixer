# Second cleanup proposal: approximately 20 GiB

**Status: awaiting exact-scope approval.** The
candidate inventory ([external evidence](README.md#external-evidence): `storage-cleanup-batch-2-candidates.json`) records allocated
sizes, inode/link accounting, active readers and experimental package manifests.
This proposal is not an authorization to delete unrelated software or evidence.

| Exact target | Allocated GiB | Effect |
|---|---:|---|
| `.artifacts/mac-reconstruction-2026-11-11/assets/` | 10.30 | Remove downloaded research weights/component data; research runs need redownload |
| `.artifacts/mac-reconstruction-2026-11-11/envs/` | 3.84 | Remove Boltz/Protenix/RFD3 experimental venvs; recreate before reuse |
| `~/.cache/uv/`, via the uv cache manager | 4.45 | Shared Python cache, not only dvbfixer; future installs may download/rebuild |
| `~/Library/Caches/pip/http-v2/` | 1.53 | Shared pip HTTP cache; future installs may download again |
| `~/Library/Caches/pip/http/` | <0.01 | Old-format shared pip HTTP cache |

Total candidate regular-file allocation is approximately **20.12 GiB**;
project-local assets/venvs alone are **14.14 GiB**. Observed link counts were
entirely accounted for within the candidate set. These are allocation-based
estimates, not guarantees about APFS snapshots, clones or concurrent activity.

## Preservation and consequences

Keep all `tmp/` research outputs and traces, workspace projects, source fixtures,
all Git refs and worktrees, and `.artifacts/.../engines/` including modified
Boltz, Protenix v1 and RFD3 source. Keep production/historical cc94/cc89 checkpoints
outside this specific research-assets directory. Keep the managed local
`dvbfixer/` runtime and the general micromamba environments. The general
`micromamba/envs/dvbfixer` interpreter was observed in use during this pass.

The earlier recovery check ([external evidence](README.md#external-evidence): `storage-recovery-check-2026-11-22.json`) found all
seven remote resources available with expected lengths/matching prefixes. It
was **not** a full remote download/restore test. Original digests/URLs remain
embedded in the initial inventory ([external evidence](README.md#external-evidence): `storage-audit-2026-11-22.json`). RFD3's hash
remains locally established, not an independently supplied upstream pin.
Extracted Boltz molecule data were fully compared against the pinned archive
before its separate approved deletion. Removing the extracted dataset in this
batch deliberately trades offline research readiness for disk space.

The three experimental venvs are not complete conda prefixes: their Python
executables symlink to the preserved general dvbfixer interpreter. Their
`pyvenv.cfg`, Python symlink targets, distribution names/versions and editable
source locations have been retained in the candidate JSON (92/96/129
distributions for Boltz/Protenix/RFD3). Preserve original experiment installation
logs, constraints and freeze files under `tmp/mac-reconstruction-2026-11-11/`.
No successful environment recreation is claimed. Reinstallation can require
additional dependency resolution; do not report these as proven identical
reproducible installations.

Keep `~/Library/Caches/pip/wheels/` (14 locally built wheels, about 68 MiB),
`~/.local/share/uv/` managed interpreters, and all unrelated application caches.
The uv cache is shared; cleaning it requires approval beyond project-local
artifacts. Cache removal may require downloads and builds in other projects.

## Active work and execution gates

An active `uv` process held `~/.cache/uv/.lock` at candidate inspection. Do not
kill that process or manually remove its lock. Use the supported cache-manager
operation and wait for its lock, or defer that portion. Recheck open readers and
installed-environment symlink references before clearing caches; if installed
environments reference uv cache entries by symlink, defer those entries rather
than breaking them. No active open files were observed in the experimental
asset/venv directories at the candidate-inspection instant. This is not proof
that no future process will launch there, so recheck immediately before removal.

Immediately before any approved execution, verify exact absolute targets and
root device/inode identities, no unexpected mount/symlink substitution, preserved
source paths/receipts, no active readers and no unclassified files added since
inspection. Record before/after filesystem space and each completed target.
Do not reinterpret a failed cache-manager cleanup as permission for broad
recursive deletion of its parent directories.

`micromamba clean --all --dry-run --json` failed on a missing AmberTools package
cache entry (`bin/amber.conda`). No micromamba cleanup ran. The 28 GiB shared
package-cache size is therefore **not** included as verified savings in this
proposal; do not bypass the failure with force-removal.
