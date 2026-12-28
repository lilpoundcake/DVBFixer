# Storage audit validation

Scope: the [audit report](storage-audit-2026-11-22.md), its
JSON inventory ([external evidence](README.md#external-evidence): `storage-audit-2026-11-22.json`) and the
[read-only collector](../../scripts/audit_local_storage.py). This is an inspection
gate, not cleanup acceptance or a scientific qualification run.

**Initial documentation status: PASS. Initial cleanup status: NOT PERFORMED.** All six initially approved
files exist; no pending checklist entries or broken local links/heading fragments
were found in the new Markdown files. Python syntax, JSON parsing, one-H1 layout,
code-fence balance and trailing-whitespace checks passed. The JSON is about
283 KiB; no large backup payloads were added. Existing unrelated working-tree
changes were left untouched.

## Checks performed

* Python source parses successfully using `ast.parse` without creating bytecode.
* Four focused `unittest` checks passed: SHA-256 correctness, missing-root status,
  hardlink accounting with file/directory symlinks, and read-only Git invocation.
  Temporary test files were isolated in the approved OpenCode temporary directory
  and removed by `TemporaryDirectory`; no user data was removed.
* The collector writes only to stdout; report output was redirected to the JSON
  inventory. It does not execute environment interpreters or cleanup commands.
* Large-file hashing was enabled. File size, mtime and inode are compared after
  hashing; instability and filesystem errors must be reviewed, not suppressed.
* Live GitHub branch heads were queried with `git ls-remote`, without changing
  local refs. No fetch, prune, checkout, branch deletion or worktree removal ran.
* Final JSON parses successfully: 13 scanned roots, zero recorded filesystem
  errors, 22 large-file records, all stable during hashing. Counts are records
  per root, not globally unique filesystem objects.
* All 46 fixture-manifest entries matched their expected SHA-256. Of 190 local
  structure/sequence files under `test/`, 34 matched a canonical fixture exactly
  and 156 did not. No fixture or manifest was modified.
* All seven embedded download-receipt assets were independently rehashed and
  matched the historical recorded SHA-256, including the 142,498,117-byte
  Protenix component pickle below the large-file cutoff. This demonstrates local
  identity, not current remote availability or an independent upstream pin for
  RFD3.

## Interpretation limits

The inventory is not a backup, a complete file-by-file manifest or a reclamation
estimate. Large-file records use a 200 MiB cutoff; smaller files are counted in
root/extension summaries. Selected local `test/` structure/sequence files have
separate hashes and comparisons against the canonical fixture manifest.
Untracked Git directories are summarized; ignored contents require separate
inspection before removing a worktree. No archive restoration, remote asset
download, environment recreation, GUI/scientific suite or replay was performed.

Conda metadata is recorded where present. Pip-only packages, venv contents,
editable sources, license material and runtime registration are not captured
sufficiently for restoration. File hashes and tracked-diff hashes are not copies
of the files or patches. Keep every preservation gate in the audit report open
until that gate has its own evidence.

## Repeat inspection

From the repository root, write a **new** output path rather than overwriting
this dated evidence. The chosen parent directory must already exist. The command
scans predefined project/sibling/environment paths and can take several minutes:

```bash
python3 -B scripts/audit_local_storage.py --hash-large > NEW-AUDIT.json
```

Without `--hash-large`, the collector inventories large-file metadata but does
not verify their content. The dated inventory contains local absolute paths and
worktree filenames; review those before publishing externally.

## Recovery continuation

The [recovery checker](../../scripts/check_local_asset_recovery.py) and
retained evidence ([external evidence](README.md#external-evidence): `storage-recovery-check-2026-11-22.json`) extend the initial
inspection. Five focused tests passed: identical extracted tree accepted;
changed bytes, extra files, path-traversal members and symlinks each rejected.
The checker never extracts archives or deserializes pickle/checkpoint contents.

All seven remote probes returned HTTP 206, advertised the expected complete
file size, and supplied a matching 1,024-byte prefix. Only bounded prefixes were
read; no whole-file remote SHA-256 or restoration claim follows from that.
Signed redirect query parameters were not retained in the report.

Boltz archive verification compared all 45,227 regular members to the extracted
directory, covering 1,820,698,819 bytes. All matched; no extra files or unsafe
entries were detected. The archive SHA-256 matched the pinned receipt and its
size/mtime/inode remained stable. The proposed
[first cleanup batch](storage-cleanup-batch-1.md) preserves the extracted files
and checkpoints and targets only the two hardlink names for the download tar.

Four additional bounded-network unit checks passed: matching prefix/length
accepted; differing local prefix and incorrect total length rejected; network
failure recorded without leaking exception URLs. Redirect query parameters were
also checked to be absent from persisted probe results.

## Approved cleanup execution

**First archive-only batch: COMPLETED.** After explicit approval, the complete
45,227-member comparison was repeated, the pinned archive digest and unchanged
inode states were checked, and `lsof` found no open readers. Exactly
`mols.tar` and `mols.tar.part` were unlinked, with each operation recorded in
the execution journal ([external evidence](README.md#external-evidence): `storage-cleanup-batch-1-execution.json`). Extracted
`mols/` remained present and both checkpoint state records were unchanged.
Measured free-space increase was 1,857,859,584 bytes, subject to concurrent
filesystem activity. No other cleanup is authorized by this result.

Post-cleanup inspection confirmed exactly 45,227 extracted regular files totaling
1,820,698,819 bytes, no symlinks in that tree, both approved archive names absent
and both checkpoint files present. JSON/Python syntax, documentation links,
balanced fences and whitespace checks passed again. These post-cleanup checks
counted extracted files and sizes; the complete byte-hash comparison was the
immediate pre-unlink check recorded in the journal.

## Research and branch catalogue

**Inspection only; no additional cleanup or ref mutation.** The
[research catalogue](research-data-catalogue.md), [branch review](branch-review.md),
JSON evidence ([external evidence](README.md#external-evidence): `research-storage-catalogue-2026-11-22.json`),
dataset TSV ([external evidence](README.md#external-evidence): `research-datasets-2026-11-22.tsv`) and
compressed per-file manifest ([external evidence](README.md#external-evidence): `research-files-2026-11-22.jsonl.gz`) cover the
explicitly listed project/research roots, not the entire laptop.

Seven focused catalogue tests passed: path-reference extraction, payload scanning
with directory-symlink avoidance, installed RECORD match/change detection,
outside-prefix RECORD refusal, ordered Git-part boundary reads, wrong part-hash
refusal and distinct-inode duplicate accounting. Syntax parses without bytecode.
No scientific pipeline or checkpoint deserialization was run.

The manifest contains 282,659 records; 225,521 stable content hashes cover
34.93 GiB. All 168 dataset groups reported zero filesystem-read errors and zero
unstable hashed files. Excluded dependency trees are explicit in the JSON.
The manifest is about 12.9 MiB compressed, not a full copy of these payloads.

All eight branches were inspected by pinned commit, including ancestry,
main-relative counts, cherry patch-equivalence, unique research documents and
pairwise containment. Their tips matched live advertised origin heads and local
tracking refs at capture; no tip drift occurred during that scan. Worktree status
and 118 changed/untracked nested research documents were inventoried separately.
This is not a backup of uncommitted changes, ignored files or detached work.

All 98,973 hashed experimental-package RECORD entries matched, with zero
deviations/errors. The 317 unhashed entries and unlisted `_virtualenv.py`/
`_virtualenv.pth` bootstrap files remain explicitly identified. These findings
do not qualify exact environment recreation or the base interpreter.

The archive readback ([external evidence](README.md#external-evidence): `git-research-archive-verification-2026-11-22.json`) streamed
all ten Git-held archives: every ordered part hash/length and 12,489 tar-member
hashes/lengths passed, with decompression drained through gzip trailers. All
12,489 corresponding local files matched; 26 other local files were `.DS_Store`.
No extraction, overwrite or archived-code execution occurred. Declared exclusions
(including browser profiles and symlinks) remain outside archive coverage.

Exact-byte duplicate analysis found 18,078 nonempty groups with distinct inodes,
totalling 14.10 GiB of theoretical duplicate allocation. This was independently
derived from hashes, not filenames, but it is not measured reclaimable space or
permission to remove evidence paths. Scientific bundle single-link requirements
and APFS/externally held storage remain explicit blockers to blind hardlinking.

Reference scanning is bounded: 14 of 545 unique committed narrative blobs exceed
2 MiB; their metadata remain indexed. Missing textual prefixes are unresolved
locations, not proof of data loss or deletion eligibility. Family summaries are
documentation/provenance triage, not a scientific revalidation of every report.

Final consistency checks passed: compressed-manifest SHA-256 and gzip/JSONL
readback; exact record/hash/byte reconciliation against all dataset groups;
168-row TSV reconciliation; archived member/local-match counts; Python syntax;
Markdown local links, headings, fences, whitespace and completed checklists.
Branch tips still matched the pinned snapshot at this final check. New catalogue
JSON/TSV/manifest evidence totals approximately 15.16 MiB; no multi-GiB payload
backup was created. Scientific data, branches and unrelated ongoing work remain
unchanged by this catalogue pass.

## APFS COW preparation

**Preparation only: zero original replacements, no new deletion.** The
[COW preparation](apfs-dedup-preparation.md) retains a
strict zero-candidate result ([external evidence](README.md#external-evidence): `apfs-dedup-plan-2026-11-22.json`) and a separate
exact-provenance proposal ([external evidence](README.md#external-evidence): `apfs-dedup-plan-provenance-2026-11-22.json`).

Eleven focused tests passed: scope boundaries, nested-worktree/browser/source
exclusions, accepted payload scope, destination traversal refusal, actual ACL
listing, ACL rows hidden behind the macOS `@` xattr marker, ambiguous ACL failure,
unknown-xattr refusal and xattr symlink refusal. Native temporary-file controls
also passed: direct clone syscall without a full-copy fallback, distinct inodes,
single links, equal initial content, independent writes in both directions,
existing-destination refusal and symlink-source refusal.

Initial invocation stopped safely on unavailable `os.listxattr`; native documented
`flistxattr(2)` replaced that assumption. The strict pass then correctly excluded
all candidates due to xattrs. A separately labelled opt-in pass allows only
identical `com.apple.provenance` fingerprints, with no stripping or rewriting.
Attribute values are transiently hashed, not persisted. Unknown attributes and
extended ACLs remain excluded; 11,507 proposal paths were explicitly ACL-checked.

The resulting scope is 2,506 groups / 9,001 targets with an allocation upper bound
of 9,261,826,048 bytes (8.626 GiB), not a measured free-space increase. Three
bounded real-file probes (System XML, sampler JSON and PDB) passed content,
ordinary metadata, link-count and exact provenance checks. Their originals were
not replaced; temporary clones were removed. Birthtime differed from the target
in all three probes, and inode/ctime changes remain known eventual replacement
effects. No committed scientific bundle was requalified or modified.

The tool deliberately has no apply/cleanup mode. Original data replacement,
atomic journals/recovery, quiescence, full fresh per-target hash checks and actual
space measurements require separate implementation/qualification and approval.
No external archive destination is available in the observed mounted volumes.

Final preparation consistency checks passed: candidate/group counts and byte
sums; native-control/probe receipts; identical permitted xattr fingerprints per
group; explicit ACL qualification; current source/target device, inode, size,
mtime and ctime unchanged across all 11,507 planned paths; JSON/Python syntax;
documentation links and completed checklists. This final check revalidated
metadata, not every payload hash; fresh full hashes remain mandatory for apply.

## Approved COW execution and complete postflight

**Completed:** 9,001 targets / 2,506 groups, with zero scientific paths removed.
The [execution record](apfs-dedup-execution.md) links original journals/summaries,
two protected stopped attempts and the final continuation. All original stopped
statuses remain intact; completion is a disjoint union of committed whole groups,
not a relabelled single uninterrupted run.

The final native suite passed **21 tests**, including publication/write isolation,
state/hash rejection, prepublication failure, simulated ENOSPC, reservation
collision, cancellation rollback, concurrent canonical/published/old-inode writes,
real child hard exit and validated recovery, independent readback rejection,
reader-scope logging, partial-prefix refusal and full-union gap/overlap/status
preservation. Source uses direct native clones, not hardlinks or full-copy
fallback. No scientific dependency, CLI pipeline or model was run by these tests.

The complete independent postflight ([external evidence](README.md#external-evidence): `apfs-dedup-complete-readback-2026-11-22.json`)
rehashed **11,507** canonical/target files, **11,821,039,188 bytes**. Every original
content digest, ordinary metadata and permitted provenance fingerprint matched;
all files remained single-linked/distinct-inode, and no managed staging,
rollback or concurrent-write artifacts remained in affected directories. The
verifier does not import publication code; its native xattr enumerator is shared
read-only plumbing, and no scientific-quality reevaluation is claimed.

Measured operation-window gains total **8.556 GiB** (first-pilot-to-final net
**8.507 GiB** including activity between runs); cumulative measured deltas with
the earlier archive cleanup are **10.287 GiB**. The
aggregate JSON ([external evidence](README.md#external-evidence): `apfs-dedup-result-2026-11-22.json`) retains exact bytes and source
report hashes. These are observed free-space changes, not guaranteed independent
extent accounting. Inode/ctime and some birthtimes changed as disclosed; no
historical scientific receipt or frozen request was rewritten. Weights,
environments, branches, worktrees and unique scientific outcomes remain present.

## Shared Python cache cleanup and preservation postflight

The [cache policy and outcome](python-cache-cleanup.md) link scoped reference
checks, preserved builds/unknown origins, public-release checks and execution.
The corrected scan found no selected cache references across 55,108 symlinks,
283 actual Python path hooks and supplemental executable/library entrypoints.
All 110,896 hashed uv RECORD entries matched; nine unclassified archives were
preserved, not discarded. Four model checkpoints misclassified by the first
path-hook scan were excluded correctly without reading/removing their payloads.

HTTP-only pip cleanup validated 2,815 quarantined files, then removed only the two
owned HTTP quarantines. Unknown-origin bodies (316) and headers were preserved
privately; the original 14 wheels and 14 origin files stayed in place. Full fresh
postflight verified **36,788 preserved file hashes / 881,809,915 bytes**, **81
literal symlinks** and all **28 local-wheel-store files**. Private-root mode 0700
and absent owned quarantines passed. This is cache readback, not full scientific
environment/research requalification or an independent off-disk backup.

The pip deletion window showed **1,568,387,072 bytes (1.461 GiB)** more free space.
Preservation costs and concurrent activity prevent claiming that as whole-pass
net recovery. Current postflight headroom was 10.524 GiB; APFS `du` figures cannot
establish exclusive extent savings. The original uv attempt returned **2** on
lock timeout; its incidental delta is excluded from reclaimed-space claims.
No force or manual uv mutation occurred and no uv process was terminated.
**uv remains deferred** pending normal lock release and fresh safety checks.

Evidence: pip journal ([external evidence](README.md#external-evidence): `pip-http-cache-cleanup-2026-11-23.json`),
uv timeout ([external evidence](README.md#external-evidence): `uv-cache-prune-2026-11-22.json`),
complete cache readback ([external evidence](README.md#external-evidence): `python-cache-postflight-2026-11-23.json`).

## Research-log retrospective restoration pilot (2026-11-26)

The [pilot](research-log-pilot.md) restored `joint-gap-pilot-1HE8-v1` from the pinned
Git archive into a new private directory: **32 files, 16,480,579 payload bytes**,
all hashed after writing, with no live study input used by the restorer. The
subsequent current-local comparison matched all 32 files, but was not a restoration
dependency. Sampling/final/refinement reports agree on 1 call, 500 updates, 201
generated atoms, all-L output and failed pair geometry. The remaining findings
are one angle defect and five clashes; visual-review hashes and both saved
adapter/transport hashes match the historical declarations.

**13 native stdlib tests passed** for safe extraction and fail-closed admission.
Ruff was unavailable in this interpreter; it was not installed. No scientific
rerun, upstream board/schema validation, Git ref mutation or deletion occurred.
The draft follows upstream experiment prose without inventing unknown execution
date/commit metadata. Restoring evidence from the same laptop does not qualify
independent backup, complete runtime reproducibility or scientific validity.

Evidence: full restoration receipt ([external evidence](README.md#external-evidence): `research-log-pilot-restore-2026-11-26.json`),
claim/custody audit ([external evidence](README.md#external-evidence): `research-log-pilot-audit-2026-11-26.json`),
[retrospective experiment draft](joint-gap-1he8-experiment-draft.md).
