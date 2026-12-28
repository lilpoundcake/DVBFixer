# First cleanup batch: Boltz download archive

**Status: completed after explicit approval of the two exact paths.** This batch did not remove environments,
models, source, scientific traces, worktrees, branches or workspace projects.

The [initial audit](storage-audit-2026-11-22.md) identified a retained download
archive alongside its extracted dataset. The
[recovery checker](../../scripts/check_local_asset_recovery.py) compares every
regular archive member with its extracted file without extracting or unpickling
anything. Results are retained in
recovery evidence ([external evidence](README.md#external-evidence): `storage-recovery-check-2026-11-22.json`).

## Exact proposed targets

Removed relative to the repository root:

```text
.artifacts/mac-reconstruction-2026-11-11/assets/boltz/mols.tar
.artifacts/mac-reconstruction-2026-11-11/assets/boltz/mols.tar.part
```

These are two hardlink names for **one** 1,855,662,080-byte payload
(about 1.73 GiB). Removing only one link frees no payload. Actual free-space
change remains subject to APFS snapshots/clones and other concurrent activity.

Keep the complete extracted `assets/boltz/mols/` directory. Keep both Boltz
checkpoints, all engine patches, environments, receipts and research outputs.
The inspected local `download_boltz2` implementation only opens `mols.tar` when
the extracted `mols/` directory is absent, so removing the download archive while
retaining a verified complete extracted directory does not trigger CCD download
on that path. Removing checkpoints, including the affinity checkpoint, is **not**
part of this batch: local startup checks both checkpoint files.

## Required gates before deletion

Verification result: all **45,227** regular archive members matched their
extracted counterparts (1,820,698,819 payload bytes); no extra files, unsafe
members, symlinks or mismatches were found. The archive matched its pinned
SHA-256 and remained stable. All seven remote asset probes returned HTTP 206
with the expected total length and matching prefix. Full remote downloads were
not attempted. Active-reader check, exact-target approval and final revalidation
were subsequently completed before unlinking, as recorded below.

1. Recorded archive SHA-256 matches the pinned receipt:
   `39e076d96dbec6b4e86982bbda16f3a53a2a60c9bdc17828d88f6f9a0c7d1fd7`.
2. Every archive file has a same-size, same-SHA-256 extracted counterpart, with
   no missing files, extra files, unsafe members or symlinks. The archive remains
   unchanged during inspection. This check preserves file bytes, not original
   tar-container metadata; exact archive recovery still needs the pinned source.
3. The pinned remote archive URL responds with the expected total length and
   matching 1,024-byte prefix. This is a bounded availability check, not a full
   remote re-download/hash verification. If remote identity cannot be trusted,
   leave the original archive in place pending separate approval.
4. Confirm no active consumer is reading the archive after verification completes.
   An `lsof` result on a hardlink can display the other name; reason about inode
   identity rather than treating those as separate files.
5. Obtain approval for these exact two unlink operations. Immediately before
   unlinking, verify both are regular files with the expected inode, size, digest
   and link count two, and reconfirm the extracted dataset.
6. Record the operations and before/after disk space. Verify the extracted
   directory and model files remain present. Do not call recursive deletion or
   force-remove worktrees as part of this batch.

## Recovery source

```text
https://huggingface.co/boltz-community/boltz-2/resolve/6fdef46d763fee7fbb83ca5501ccceff43b85607/mols.tar
```

Download only when needed, to a new staging file with sufficient free space;
verify both size and the full SHA-256 above before publication. Do not use the
old mutable-`main` downloader or automatically execute/extract unverified data.
No inference or scientific replay is claimed by this storage check.

## Execution result

The user explicitly approved only the two archive hardlink names. The
execution journal ([external evidence](README.md#external-evidence): `storage-cleanup-batch-1-execution.json`) records the repeated
full archive/member comparison, unchanged target inode/size/mtime, expected link
counts, empty active-reader check, and each individual unlink operation.

* Removed exactly two names for one 1,855,662,080-byte archive payload.
* Unique regular-file allocation unlinked: 1,855,664,128 bytes.
* Observed free-space increase across the operation: 1,857,859,584 bytes
  (about 1.73 GiB). Other activity means this is not an exact causal measurement.
* Extracted `mols/` remained present; both checkpoint inode/size/mtime/link-count
  records were unchanged. No recursive removal or Git mutation ran.

The dated initial audit/recovery JSON files remain pre-cleanup snapshots; their
`cleanup_performed: false` fields describe those inspections, not current state.
Do not rerun the archive-comparison script after this cleanup unless the archive
has first been restored and fully digest-verified. The normal inventory collector
can still be run to a new output file without restoring the archive.
