# Local storage audit — 2026-11-22

**Initial inspection snapshot: no deletion during the initial audit.** A later,
separately approved [first cleanup batch](storage-cleanup-batch-1.md) removed
only two Boltz archive hardlink names, reclaiming about 1.73 GiB. No branches,
worktrees, environments, checkpoints or scientific results were removed.
This document is a preservation checklist, not general deletion approval. A recorded checksum does not
replace the corresponding artifact. See the machine-readable inventory ([external evidence](README.md#external-evidence): `storage-audit-2026-11-22.json`),
[collector](../../scripts/audit_local_storage.py) and [validation](validation.md).

## Scope and accounting

Local checkout at `7ded57e27b054dc3d93bc6ac9fc25b587c68814c`, registered
worktrees, selected project-related environments and downloaded resources.
The disk had approximately **1.7 GiB free** at the start of this pass, down from
3.5 GiB in the preliminary inspection. No new backup archive was created on this
nearly full volume. Existing archives were not removed or assumed verified.

Initial `du` allocated sizes (rounded, not guaranteed reclaimable space):

| Location | GiB | Disposition before further checking |
|---|---:|---|
| Main checkout | 39.6 | Never delete as a unit |
| `.artifacts/` | 19.8 | Separate public assets from modified source and evidence |
| `tmp/` | 15.6 | Preserve research evidence and nested worktrees |
| Sibling `../dvbfixer-pdbfixer-research/` | 16.2 | Preserve; includes dirty nested worktree |
| `dvbfixer/` inside checkout | 2.2 | Managed runtime, not redundant Python source |
| `~/micromamba/envs/dvbfixer` | 3.8 | Preserve until active installation is identified |
| `~/micromamba/envs/dvbfixer-protpardelle-apple` | 2.2 | Preserve until runtime references are checked |
| `~/micromamba/pkgs` | 27.9 | Shared cache, not wholly attributable to this project |
| `test/` | 0.56 | Local experiments; compare source inputs with tracked fixtures |
| `gui/node_modules/` | 0.50 | Reinstallable in principle; verify lock/toolchain first |
| `gui/structures/` | 0.16 | User-owned projects; preserve |
| `.git/` | 0.35 | Shared Git object database; branch deletion yields little space |
| `tests/fixtures/` | 0.02 | Canonical regression inputs; preserve |

The JSON counts regular-file allocation, excluding directory metadata; `du`
includes directory allocation too. Hardlinks are deduplicated **within each
scanned root**, not across roots. Main
checkout totals include nested worktrees. APFS clones, snapshots, compression and
links outside the inspected roots prevent a reliable prediction of freed bytes.
Do not add every row together. The live scan is not a frozen filesystem snapshot.

## Downloaded assets: best candidates after restoration checks

`.artifacts/mac-reconstruction-2026-11-11/assets/` accounts for about 12.0 GiB.
The inventory embeds the later download receipts, including full URLs, declared
sizes and original hashes, so their provenance does not depend solely on `tmp/`.
Current large-file hashes are recorded separately from these historical claims.
All seven receipt assets were independently rehashed in this pass, including
the component pickle below the large-file inventory cutoff; all seven matched.
No remote download or byte-for-byte restoration was tested by this audit.

| Asset | Restoration evidence | Remaining gate |
|---|---|---|
| Boltz `boltz2_conf.ckpt`, `boltz2_aff.ckpt`, `mols.tar` | Immutable Hugging Face revision `6fdef46d763fee7fbb83ca5501ccceff43b85607`; hashes in [Boltz deployment notes](../../deploy/boltz-2/README.md) and embedded `boltz-assets-attempt02.json` | Confirm live availability/terms, consumers and measured hashes before removal |
| Boltz extracted `mols/` (~1.8 GiB) | Parent `mols.tar` retained | Verify archive integrity and extraction reproduces required members; not yet done |
| Protenix v1 checkpoint and component data | Embedded `protenix-assets.json`; hashes in [profile lock](../../deploy/protenix-v1/profile-lock.json) | URLs are not immutable revisions; require expected digest after any future download |
| `rfd3.ckpt` (~2.5 GiB) | Embedded URL, size and local SHA-256 from `downloaded-assets.json` | Original receipt has **no independently supplied upstream hash**; preserve that distinction and check availability |
| cc94 weights in `models/` and `.artifacts/apple-cc94/` | Matching SHA-256 `a58c009ead22b6f79ef61d44e258b432b0fada1dfd8d44cb7a137d7459038a15`; [official archive instructions](../../deploy/protpardelle-1c/cc94.md#obtain-the-pinned-weights) | Two separate inodes, 301,344,516 bytes each; identify all consumers before consolidating paths |
| Historical cc89 checkpoint | Frozen replay may require it | Do not substitute cc94 or remove merely because cc94 is current |

**Boltz trap:** `.ckpt.part` and `mols.tar.part` are hardlinks to their completed
files (same device/inode, link count two). Removing only the `.part` names
reclaims no file payload. Deleting both names is an asset deletion, not merely
temporary-file cleanup. The first `download-assets.py` uses mutable `main` and
old expected Boltz hashes; use the later pinned receipt, not that original script.

## Environments and engine clones: not yet safe to remove

The local `dvbfixer.dvbfixer-install.json` declares `dvbfixer/` as a
`runtime:protpardelle-mps` installation. Its `runtime-plan.json` binds engine
revision, patch and environment specs. Its `sampling/` and `refinement/` prefixes
are about 1.5 and 0.7 GiB, respectively. Preserve `evidence/`, `candidates/`, the
installation marker and the plan. Directory naming alone does not establish
that this runtime is unused.

The reconstruction experiment also has `boltz`, `protenix` and `rfd3`
environments (~3.8 GiB combined). Inventory includes conda package identities and
history digests where available, but **not complete pip exports, editable source,
license files or a successful recreation test**. These are blockers, not implied
restore guarantees. Do not copy MODELLER credentials into a tracked report.

Three engine checkouts have modified tracked source. Boltz contains:
`src/boltz/model/models/boltz2.py` and
`src/boltz/model/modules/diffusionv2.py`; Protenix v1 contains changes to
`generator.py`, `protenix.py` and `sample_confidence.py`; RFD3 contains changes
to `models/rfd3/src/rfd3/utils/inference.py`. The observed Boltz HEAD is
`1431d573c3a02a2cb6b5c3b775e7128c7a98d539`, not the hook-spike README's
`b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc`. Preserve the actual local revision
as well as its patch rather than assuming the README recreates this checkout.
An upstream commit alone cannot restore
these modifications. Before deleting any engine: capture HEAD, complete tracked
patch, untracked source and dependencies; compare against maintained patches in
`deploy/`; verify the captured state outside the deletion target. A diff hash is
only evidence of state, not a backup.

Do not run broad conda/mamba cache cleanup yet. Shared package-cache entries may
be linked into environments or hold unrelated software (including large
PyRosetta packages). Deleting cache symlink targets can break environments;
claimed cache size is not expected reclamation. Use manager-supported dry runs
and inspect links/active users before any narrowly approved cache operation.

## Research outputs: preserve evidence, not just prose

Largest groups include:

* `tmp/mac-real-gap-continuation-2026-11-12/`: ~6.1 GiB.
* `tmp/anchor-calibration-2026-11-14/`: ~2.5 GiB.
* Sibling research checkout's `tmp/pdbfixer-research/`: ~12.5 GiB.

One sibling run, `post-hydrogen-local-noop-native-01/`, is ~3.8 GiB.
Its `path-01/whole-{1,2}-path.json.gz` files alone are about 762 and 758 million
bytes. These are already compressed experimental traces, not environment caches.
Some neighboring `pytest-*` directories are ~229 MiB each; their names alone do
not establish that their contents are disposable. The inventory records large
file identities, hashes and aggregate extension sizes for further triage.

Before reducing a run, make an explicit per-run keep list containing original
inputs/FASTA, declarations/seeds, frozen requests, raw native proposals,
validation/rejection reports, accepted outputs, trace/provenance required to
re-audit claims, and unique scripts/patches. Preserve negative results too.
Then map each expendable intermediate to the exact retained inputs and command
needed to reproduce it. For irreplaceable bulk evidence, use a verified external
archive with checksum and readback **before** deleting the local original.
A summary table is not a scientific-evidence backup.

`tmp/branch-cleanup-20261117-114245/` contains a ~185 MiB
`portfolio-worktree.tar.gz`, a manifest and the pre-cleanup branch list. Its
existence does not prove that it contains the current worktree or can restore it.
Do not delete this previous safety copy without comparing archive members and
contents to its manifest and current untracked files.

## Git branches and worktrees

Read-only `git ls-remote --heads origin` confirmed eight live remote branches
matching the locally recorded tips at inspection time. No fetch, prune or remote
deletion was performed. The JSON records exact refs and left/right commit counts.

Three non-main local branches are ancestors of `main`:

* `fix/ci-hydrogen-bond-geometry`
* `fix/gui-workflow-usability`
* `fix/python-steric-exclusions`

These are branch-cleanup candidates **only after worktree state is preserved**.
Three worktree registrations are marked prunable, while the GUI worktree still
exists. Removing branch names does not remove large output directories or promise
significant disk savings.

The four remaining non-main branches are not established duplicates:
`feature/chemical-reconstruction`, `feature/portfolio-bundle-publication`,
`research/mac-reconstruction-real-gaps`, `research/openmm-upstream-report`.
Do not force-delete based on similar names or historical merge activity.

| Branch | Commits only in `main` | Commits only in branch |
|---|---:|---:|
| `feature/chemical-reconstruction` | 35 | 118 |
| `feature/portfolio-bundle-publication` | 13 | 1 |
| `research/mac-reconstruction-real-gaps` | 3 | 4 |
| `research/openmm-upstream-report` | 35 | 73 |

These are ancestry counts, not a patch-equivalence analysis. Some changes may
have been squash-merged or independently reproduced; that remains unverified.

The nested sibling `pre-stereo-baseline-01` worktree contains modified tracked
files and untracked research documents. The inventory retains complete porcelain
status (untracked directories summarized), not file contents. Main `tmp/` also contains registered worktrees at
`composed-input-preparation-worktree` and `merge-five-20261110`, each with
untracked `tmp/` data. **Never recursively delete `tmp/` or the sibling checkout.**
Inspect ignored files as well as ordinary status before worktree removal; a clean
porcelain status alone is insufficient. Preserve nested registrations first.

## Small, lower-risk candidates

* GUI `node_modules/`: check exact Node/npm requirements, lockfile and running
  jobs; reinstall and run typecheck/tests before treating it as reproducible.
* `build/`, `.mypy_cache/`, `.ruff_cache/`, `.pytest_cache/`: check no active
  process owns them; low potential savings relative to model data.
* Local `test/`: compare source PDB/FASTA hashes and provenance against
  `tests/fixtures/`; preserve unmatched inputs. Do not assume matching basenames
  imply matching contents. Never change the fixture manifest to hide a mismatch.
* `FF/charmm36-mar2019-cphmd.ff/` is untracked user material, not an established
  disposable cache.

This pass verified **46/46 fixture-manifest entries** without modifying them.
It hashed **190** local structure/sequence files under `test/`: **34** had at
least one exact match in the fixture manifest and **156** had none. This is a
content comparison, not source/output classification. Generated structures can
be among the unmatched files; matching files may still carry local context worth
preserving. Individual paths, sizes, hashes and matching fixture paths are in
`local_test_structure_comparison` in the JSON inventory. No input was moved.

## Next approval gate

No directory is approved for bulk deletion by this report. The subsequently
approved archive-only exception is recorded in the first-batch document.
Any further cleanup proposal
must specify exact paths, expected *incremental* savings, active consumers,
preservation or restoration evidence, and remaining risks. Start with verified
public assets or reproducible dependencies, not uncommitted research or raw
scientific evidence. Recheck disk space, refs, file identity and current status
immediately before executing any separately approved cleanup.

## Recovery verification follow-up

The bounded recovery checks ([external evidence](README.md#external-evidence): `storage-recovery-check-2026-11-22.json`) passed for
all seven URLs (HTTP 206, expected length and matching first 1,024 bytes).
All 45,227 Boltz tar file members matched their extracted counterparts, with no
extra files or unsafe entries; archive SHA-256 also matched. These checks narrow
the first proposal to the archive's two hardlink names, **not** the extracted
dataset, engines, checkpoints or environments. See the exact paths and remaining
approval gates in [first cleanup batch](storage-cleanup-batch-1.md).
