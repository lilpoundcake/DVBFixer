# Shared Python cache cleanup

Date: 2026-11-22. User approved the cache-first continuation, preserving local
builds and environment references. This is **not** approval to remove research
weights, environments, results or unrelated application caches.

## Scope and evidence

* uv archive/reference inventory ([external evidence](README.md#external-evidence): `python-cache-inventory-2026-11-22.json`):
  438 archive directories: 388 prebuilt, 41 built, nine unclassified. All 110,896
  hashed wheel RECORD entries matched. Unclassified archives lack the ordinary
  wheel layout; preserve them rather than assuming they are disposable.
* Entrypoint check ([external evidence](README.md#external-evidence): `cache-entrypoint-reference-check-2026-11-22.json`): additional
  user executable/library paths, beyond project and known environment roots.
* pip inventory ([external evidence](README.md#external-evidence): `pip-cache-inventory-2026-11-22.json`): 1,407 HTTP response bodies,
  with safe selected origin fields and SHA-256, plus 28 local-wheel-store files
  (14 wheels and their origin records).
* Public release checks ([external evidence](README.md#external-evidence): `cache-public-release-check-2026-11-22.json`): four public
  downloads with non-simple ETags were matched by full body SHA-256 to live PyPI
  release metadata (Torch 2.13/2.14, Plotly, Ruff). No full downloads were needed.

Other public PyPI response bodies were checked against their cached simple
ETag digests; that is recorded download-cache identity, not an independent current
remote restoration test. The local shell's public-metadata request timed out;
the successful four release lookups used tool-network fetch instead. No private
package names or cache credentials were sent for external verification.

## References and preservation policy

The corrected scan checked 55,108 symlinks and 283 actual Python path-hook files
in project/known environment roots, plus user executable/library entrypoints.
No references to the selected uv/pip HTTP cache were found; no scan errors
remained. This is scoped coverage, not a universal proof about every possible
application on the laptop. `UV_LINK_MODE` was not set in the inspection process.

The original scan incorrectly treated four model checkpoint `.pth` files as
oversized Python path hooks. They were not read or removed; the corrected check
limits hooks to Python site/dist-package contexts and retains that distinction.

Before any cache purge, preserve the 50 built/unclassified uv archive trees,
source-build metadata/source trees and cached-environment metadata. Use a private,
ignored `.artifacts/cache-preservation-2026-11-22/` destination, preserving literal
symlinks and verifying every copied regular file by full SHA-256. Source copies
are read-only snapshots, not independently qualified runnable installations.

Keep `~/Library/Caches/pip/wheels/` **in place and unchanged**, including compiled
ParmEd/ProDy and other local builds. Preserve 316 unknown-origin HTTP bodies and
their headers (~28.5 MiB of bodies) outside the HTTP cache before clearing it.
Private cache headers may contain sensitive values: backup stays under a mode-700
parent inside ignored `.artifacts/`; do not publish that payload. Inventory docs
contain hashes/paths and selected public metadata, not raw authentication headers.

## uv: supported manager only

Use the documented
[`uv cache prune --ci`](https://docs.astral.sh/uv/concepts/cache/#caching-in-continuous-integration)
mode: remove prebuilt-wheel/unpacked-source cache entries while retaining built
wheels. Never edit/delete uv cache entries directly or pass `--force`.
The manager must acquire its own cache lock; a bounded child-only lock timeout
may report deferral instead of waiting indefinitely. Existing uv processes are
not terminated.

Four `uv run` processes were observed holding only the uv root lock during this
pass. That blocks cache mutation, not a checksum-verified **read-only preservation
copy**. Cache-content readers (other than the lock) would defer the snapshot too.
The manager still must refuse/wait if those processes remain active at cleanup.

## pip: HTTP-only boundary

Do not run blanket `pip cache purge`, which would also remove local built wheels.
After verifying preserved unknown bodies and checking active HTTP consumers,
rename only `~/Library/Caches/pip/http-v2` and old `http` to fresh private sibling
quarantine names. Validate every quarantined regular file against either the
known-public cache inventory or a verified preservation copy; reject symlinks,
special files, mounts and newly unclassified entries. Delete only those exact
owned quarantines with symlink-safe removal. Newly recreated live HTTP caches
are not touched, and the wheel store is never renamed or deleted.

## Execution and complete preservation readback

The pip execution journal ([external evidence](README.md#external-evidence): `pip-http-cache-cleanup-2026-11-23.json`) records
successful HTTP-only cleanup: **2,815 files** validated before quarantine removal,
with **1,568,387,072 bytes (1.461 GiB)** observed free-space gain during deletion.
Both owned quarantines are absent. No environment, research weight, result,
branch or worktree was selected for deletion in this pass.

The preservation manifest ([external evidence](README.md#external-evidence): `cache-preservation-manifest-2026-11-22.json`) retains
52 copied trees, 36,788 regular files and 81 literal symlinks. The
postflight ([external evidence](README.md#external-evidence): `python-cache-postflight-2026-11-23.json`) independently rehashed every
preserved regular file (**881,809,915 bytes**) and verified every literal symlink;
all 28 original local-wheel-store files also matched. The private preservation
root remains mode 0700. It is on the same disk, not an independent disaster backup.

The uv receipt ([external evidence](README.md#external-evidence): `uv-cache-prune-2026-11-22.json`) records return code **2**, a
five-second lock timeout. **uv cleanup is deferred**, not completed: no force,
manual cache deletion or process termination occurred. Retry the supported
command only after ordinary consumers release their locks, with fresh reference,
active-use and preservation checks. Its incidental free-space delta is not counted
as cleanup savings.

At postflight, free space was **11,299,672,064 bytes (10.524 GiB)**; immediately
after pip deletion it was 11,749,679,104 bytes. Concurrent laptop activity makes
these observations different. The 1.461 GiB is a deletion-window measurement,
**not a proven net gain for the entire cache pass**, including preservation.
The retained snapshot's logical size is about 841 MiB; `du` is not exclusive
physical extent accounting on APFS, and clone copies may fall back to copying.
Neither cache nominal allocation nor cumulative operation-window gains promise
the same current free-space increase. Installed packages can share cache blocks.

The report filenames use the local maintenance date 2026-11-23 while UTC receipts
remain 2026-11-22; original timestamps have not been rewritten.
