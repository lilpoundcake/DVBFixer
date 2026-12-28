# Approved APFS deduplication execution

Date: 2026-11-22. Continuation explicitly requested after the
[preparation and disclosed metadata effects](apfs-dedup-preparation.md).
Scope: the exact prepared COW plan, pilot first, then the remainder only if
integrity and measured reclamation pass. No scientific pathname, unique outcome,
weight, environment, branch or worktree may be removed.

**Completed:** all 9,001 selected copies in 2,506 groups were compacted, retaining
every path and original content hash. The
complete postflight ([external evidence](README.md#external-evidence): `apfs-dedup-complete-readback-2026-11-22.json`) rehashed all
11,507 canonical/target files (11,821,039,188 bytes) and passed ordinary metadata,
provenance, single-link/distinct-inode and temporary-leftover checks.

Observed run-window free-space increases total **8.556 GiB**; first-pilot start to
last-continuation finish gives **8.507 GiB net** across intervening activity.
With the earlier archive-only cleanup, observed operation-window deltas total
about **10.287 GiB**. These are measurements, not exact extent attribution; other
filesystem activity and journal/report writes affect the numbers. The
aggregate result ([external evidence](README.md#external-evidence): `apfs-dedup-result-2026-11-22.json`) retains both measures and the
individual original-run states. Free space at aggregate capture was ~10.0 GiB.
`du` and individual `st_blocks` may still count shared extents more than once;
their apparent directory sizes need not fall with the volume's actual usage.

## Implemented publication protocol

The [execution tool](../../scripts/apply_apfs_dedup.py) uses an exclusive process
lock shared by pilot/remainder runs, an exact input-plan SHA-256, exclusive
JSONL journals and source/target state guards. Selected paths are checked against
the current two research `tmp/` roots, current nested worktrees and committed
bundle subtrees. It refuses active candidate readers and checks at least 512 MiB
of free headroom before each group. Reader checks are refreshed periodically
for still-pending files; finished files are not modified again. Observed readers
are retained with PID/command/path on refusal in the amended tool;
operator quiescence is still required, not universally enforced on other apps.

For every target:

1. Read-only no-follow descriptors validate planned identity/permissions/mtime/
   ctime, full current SHA-256 and exact permitted provenance attributes.
2. A fresh COW rollback clone retains old target content. A separate fresh COW
   staged file shares the canonical content; neither operation uses hardlinks
   or falls back to a full file copy.
3. Restore/check ordinary target metadata, verify complete content/attributes,
   single link and ACL absence, sync temporary files/directory and durably journal
   prepared states. Recheck originals and staging before publication.
4. Atomically replace the target; never unlink its pathname first. Re-read full
   content/metadata and canonical guards, then durably record validation.
5. Detect old-inode concurrent writes before releasing the rollback holder.
   Preserve an additional `.concurrent` clone if such a write is observed and
   stop. Do not silently discard another writer's updates.
6. Release only the verified rollback clone, sync the directory and record
   commitment. Original open descriptors close after the transaction so old
   blocks can actually be reclaimed.

Catchable failures/cancellation attempt rollback only when the published target
is still the exact unchanged version written by this transaction. Concurrently
changed targets or uncertain temporary objects are retained for manual review.
Hard termination retains the journal and the old-content rollback clone until
the release gate. Unknown reservations are never adopted or recursively deleted.

## Qualification before user data

The initial eleven [native transaction controls](../../tests/test_apfs_dedup_tools.py)
passed on disposable fixtures: byte/metadata/single-link publication and write
isolation; stale target and wrong hash; prepublication failure; cancellation
rollback; simulated ENOSPC; reservation collision; changed canonical; concurrent
published-target edit; old-inode writer preservation; and a real child-process
hard exit after publication followed by explicit validated recovery.

These controls qualify this bounded filesystem operation, not a scientific
pipeline or the whole software package. Native tests are explicitly macOS-only;
no broad skip hides a resource failure on the tested platform.

## Execution evidence

Pilot/remainder journals and final results are recorded here after independent
postflight. The initial plan remains a pre-execution snapshot: target inode/
ctime/birthtime changes from successful publication must not be mistaken for
unexplained edits or silently written into historical scientific receipts.

No scientific content hash, protocol, outcome or sidecar is rewritten by this
operation. Files remain independently writable, but now share physical blocks;
this is storage compaction, **not an independent backup**. Later writes can need
additional free space. Retain provenance snapshots and obtain an external backup
for independent disaster recovery.

## Pilot and protected stop

The pilot summary ([external evidence](README.md#external-evidence): `apfs-dedup-pilot-2026-11-22.json`),
journal ([external evidence](README.md#external-evidence): `apfs-dedup-pilot-2026-11-22.jsonl`) and
independent postflight ([external evidence](README.md#external-evidence): `apfs-dedup-pilot-readback-2026-11-22.json`) confirm all 73
XML target paths/content/ordinary metadata/provenance, distinct inodes and single
links. All 74 canonical/target files were rehashed. Observed space increase was
318,652,416 bytes (about 303.9 MiB), versus a 320,237,568-byte allocation bound.
This cleared the deliberately conservative 75% measured-reclamation gate before
starting the remainder. Filesystem activity can affect the measured delta.

The first remainder attempt ([external evidence](README.md#external-evidence): `apfs-dedup-remainder-2026-11-22.json`) stopped at an
active-reader gate **between groups**, after 160 complete groups and 3,794 target
commits. Its observed space increase was 5,299,269,632 bytes. The initial version
did not capture the actor details; no specific reader identity is asserted.
No reader remained at follow-up inspection. A separate
completed-prefix postflight ([external evidence](README.md#external-evidence): `apfs-dedup-prefix-readback-2026-11-22.json`)
rehashed all 3,954 files in those complete groups and verified their bytes,
ordinary metadata/provenance, single links and absence of temporary leftovers.
It explicitly reports a **verified prefix**, not a successful whole initial run.

Continuation starts at group 161 in a new journal, never reruns changed-inode
targets or overwrites the stopped attempt. Reader refusal remains active. The
amended gate checks only still-pending paths: indexing/reading finished files
cannot cause changes to those files, and final postflight still checks them.

The first continuation ([external evidence](README.md#external-evidence): `apfs-dedup-resume-2026-11-22.json`) also stopped between
groups after 1,856 groups / 4,645 targets. This time the journal captured a `git`
reader of an **already committed** `.npz` file, not a pending replacement.
Its independent completed-prefix readback ([external evidence](README.md#external-evidence): `apfs-dedup-resume-prefix-readback-2026-11-22.json`)
passed all 6,501 canonical/target files. The final tool correction restricts
consumer gating to pending paths; it does not ignore consumers of files still
scheduled for replacement.

The final continuation ([external evidence](README.md#external-evidence): `apfs-dedup-final-2026-11-22.json`) completed the remaining
489 groups / 489 targets from group 2017. The exact disjoint group coverage is:

| Original attempt | Half-open group interval | Committed target files | Original status |
|---|---|---:|---|
| Pilot | `[0, 1)` | 73 | completed |
| Remainder | `[1, 161)` | 3,794 | stopped_or_partial |
| First continuation | `[161, 2017)` | 4,645 | stopped_or_partial |
| Final continuation | `[2017, 2506)` | 489 | completed |

The complete union postflight validates every original journal/summary binding,
rejects overlapping/missing groups and independently rehashes every file again.
It does **not** relabel either stopped attempt as a successful whole run. All
four original JSONL journals remain retained. The final native test suite passed
**21 controls**, including partial-prefix and full-union refusal cases.

The initial catalogue/manifests remain pre-COW snapshots. Expected inode/ctime/
birthtime differences are bound to explicit old/new transaction states rather
than silently updating historical scientific input evidence. Content bytes,
ordinary metadata, provenance and scientific outcomes remain unchanged. No
model resampling, minimization or scientific-quality reevaluation ran.
