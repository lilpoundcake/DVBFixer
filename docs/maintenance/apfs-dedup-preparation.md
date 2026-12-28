# Non-destructive APFS deduplication preparation

**Historical preparation snapshot:** no original was replaced during the tests
described here. The subsequently approved [execution](apfs-dedup-execution.md)
completed the exact 9,001-copy plan with full postflight and ~8.5 GiB measured
space recovery. This page remains the pre-execution qualification record.
This is a continuation of the [research catalogue](research-data-catalogue.md), not approval
for the earlier large deletion proposal. No external disk is mounted; at the
start of this pass the internal APFS Data volume had approximately 1.6 GiB free.
A new full backup/archive on this disk would be unsafe.

## Proposed mechanism

macOS `fclonefileat(2)` creates a distinct file inode sharing data blocks with a
source file. Writes to either file remain private through copy-on-write. This
differs from hardlinks: retained scientific paths can still have link count one
and independent writes. The filesystem supports this mechanism, but shared
extents are **not an independent backup**, and future writes can need new space.

The [preparation tool](../../scripts/prepare_apfs_dedup.py) itself has **no apply mode**;
the separately tested [execution tool](../../scripts/apply_apfs_dedup.py) requires
explicit execution and exact plan-digest binding.
It opens originals read-only, selects candidates from the retained manifest and
creates only temporary clones under the explicitly provided scratch directory.
It calls the native API directly with a stable no-follow source descriptor;
clone errors fail rather than silently copying file payloads. `/bin/cp -c` is not
used because its documented behavior can fall back to a full copy.

## Exact scope and exclusions

The strict initial plan ([external evidence](README.md#external-evidence): `apfs-dedup-plan-2026-11-22.json`) records the first
metadata exclusion outcome: **zero candidates**, because accessible extended
attributes were present. It remains retained rather than overwritten. The
separate exact-provenance continuation records canonical and
target paths, content digests, size, device/inode and current metadata. The first
proposal is restricted to large, already hashed `.json`, `.xml`, `.pdb`, `.npz`,
`.npy`, `.gz` and `.log` payloads under main `tmp/` and the sibling research
checkout's `tmp/`. The default minimum is 256 KiB.

### Prepared candidate result

The exact-provenance plan ([external evidence](README.md#external-evidence): `apfs-dedup-plan-provenance-2026-11-22.json`) contains
**2,506 equal-content/metadata groups**, with one retained canonical file and
**9,001 proposed clone-backed replacements**. All paths would remain present.
The allocation-based upper bound is **8.626 GiB**, split as follows:

| Scope | Proposed replacement files | Allocation upper bound |
|---|---:|---:|
| Main `tmp/` | 3,226 | 2.722 GiB |
| Sibling research `tmp/` | 5,775 | 5.904 GiB |

All 11,507 canonical/target paths passed a separate extended-ACL check, including
explicit ACL rows when the `@` xattr marker hides the `+` marker. Three bounded
real-file clone probes passed full content/ordinary metadata checks and retained
the exact Apple-provenance fingerprints. In all three probes the clone birthtime
differed from the corresponding target, so this effect is known, not hypothetical.
No real-file replacement happened in these probes.

The largest group is 74 byte-identical System XML files: one canonical and 73
replacement candidates, at most **305.4 MiB** of redundant allocation. This is a
bounded pilot selected after preparation. Its later executed result and the
complete continuation are documented separately. The preparation alone did not
free the proposed 8.626 GiB.

It excludes other project roots, source scripts, downloaded weights, installed
environments, nested registered worktrees, browser profiles, licensing-audit
material, symlink parents, hardlinked/special files, files changed since the
manifest, special ownership/mode/flags, accessible extended attributes, extended
ACLs and committed `bundle.json` subtrees. The explicit
`--allow-exact-provenance` continuation permits only `com.apple.provenance`,
and only groups with identical attribute lengths/hashes. It does not remove,
rewrite or ignore the attribute. Unknown attributes remain excluded. Open files observed by `lsof` are
excluded. Failed or ambiguous metadata inspection does not grant eligibility.

These exclusions intentionally mean the first COW proposal is smaller than the
14.10 GiB theoretical corpus-wide duplicate count. Neither allocation counter
proves how much space will actually be reclaimed: files can already share APFS
extents, and snapshots or other holders can keep old blocks alive.

## Qualification and metadata limits

Native synthetic controls check clone success without copy fallback, distinct
inodes, single links, initial equal bytes, write isolation in both directions,
refusal to overwrite an existing destination and refusal of symlink sources.
Bounded real-file probes clone a representative canonical payload into scratch,
apply the corresponding target's ordinary mode/mtime, check full SHA-256,
ownership/mode/mtime/flags, link count, ACL absence and exact allowed-xattr
fingerprints, and verify the two
originals' identities/content-related metadata did not change. Scratch clones are
then removed, not published over the target.

**Inode and ctime would change on eventual replacement; birthtime may change.**
The prototype does not restore birthtime or claim complete filesystem-metadata
identity. Source/target mode, owner/group, mtime and flags are checked; reads may
update atime according to mount policy. A scientific receipt binding only content
is different from an application depending on inode identity or file watchers.
Committed bundles remain excluded until independent reader qualification.

The first preparation invocation stopped on unavailable Python `os.listxattr`
after its temporary synthetic controls, before writing a plan or modifying any
original. The corrected tool uses documented native `flistxattr(2)` on a
no-follow descriptor, reading only whether accessible attribute names exist;
attribute values were not read by that strict first pass. The separate opt-in
continuation uses documented `fgetxattr(2)` to read only the allowed provenance
value transiently and records its length/SHA-256, **never its raw value**. Native
clones must preserve the same fingerprint in bounded real-file probes. A missing
metadata API is not interpreted as absence of attributes.

## Gates before any actual replacement

1. Obtain approval of an exact candidate subset and acceptance of filesystem
   identity/birthtime effects. This plan alone is not authorization.
2. Quiesce relevant workflows; refresh branch/worktree state and reader checks.
   Revalidate every original via no-follow descriptors and current full hashes,
   not just the earlier manifest or file size/mtime.
3. Test a bounded real-data **pilot** with independent artifact/readback checks
   and actual free-space measurements; do not begin by replacing every candidate.
4. Implement exclusive journals, fresh staging names on the target filesystem,
   metadata validation, fsync and atomic per-path publication. Never unlink a
   target first or use a full-copy fallback on this nearly full volume.
5. Retain a recoverable original-content copy until post-publication verification.
   One possible same-filesystem strategy is a temporary COW clone of the old
   target: it retains the old extents until the journaled validation/release gate.
   This is not an external backup and is not yet an implemented apply protocol.
6. Test interruption/cancellation, target/source changes, full-disk errors,
   pre-existing staging files, permissions and recovery before scaling up.
   Preserve uncertain leftovers; never automatically adopt or delete them.
7. Post-publication full byte/metadata checks must pass before any old-block
   holder is released. Preserve all scientific paths, source/negative-result
   roles and independent-write behavior. Log incremental measured reclamation.

No branch was removed, no workflow capability disabled and no scientific result
discarded by this preparation. Cold archiving still requires an explicitly chosen
external destination and verified restoration, not merely this clone proposal.
