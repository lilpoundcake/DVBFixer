# Storage audit documentation plan

Approved scope: inspect local storage and document evidence before cleanup.
Do not delete files, change environments, prune worktrees or delete branches.

- [x] `docs-plan.md`: scope and completion checklist.
- [x] `docs-links-todo.md`: unresolved documentation links.
- [x] `storage-audit-2026-11-22.md`: findings and preservation gates.
- [x] `storage-audit-2026-11-22.json`: local inventory and verification evidence.
- [x] `../../scripts/audit_local_storage.py`: repeatable read-only inspection.
- [x] `validation.md`: verification results and limitations.

Order: collect inventory; inspect provenance and retained work; write findings;
validate JSON, script and relative documentation links. No cleanup is authorized
by the existence of this inventory. Documentation is not a backup of scientific
artifacts or uncommitted source changes.

## Recovery verification continuation

User authorized the next verification pass before proposing cleanup. The scope
remains non-destructive until approval of exact deletion targets.

- [x] `../../scripts/check_local_asset_recovery.py`: bounded remote probes and
  read-only archive/member comparison.
- [x] `storage-recovery-check-2026-11-22.json`: retained recovery-check evidence.
- [x] `storage-cleanup-batch-1.md`: exact candidate paths, savings and safeguards.
- [x] Update audit and validation with recovery results and remaining limits.

## Explicitly approved archive-only cleanup

The user subsequently approved unlinking only `mols.tar` and `mols.tar.part`
after repeated checks. This exception does not authorize any directory,
environment, worktree, branch, checkpoint or scientific-evidence deletion.

- [x] `storage-cleanup-batch-1-execution.json`: preflight and operation journal.
- [x] Update documentation to distinguish initial snapshots from completed cleanup.

## Larger-batch investigation

The user requested savings of tens of GiB rather than archive-only cleanup.

- [x] `storage-cleanup-batch-2-candidates.json`: exact candidate sizes, package
  manifests, active-reader check and cache-cleaner blocker.
- [x] `storage-cleanup-batch-2.md`: project-local and shared-cache scopes,
  preservation rules, consequences and execution gates.

Candidate scope totals approximately 20.12 GiB. No second-batch deletion has
been approved or performed merely by creating this proposal.

## Research and branch preservation catalogue

User requested full project/branch data review and research documentation before
cleanup, including concrete branch recommendations. No further deletion is in
scope. Branch tips and worktrees may change concurrently; pin inspected commits
and report drift rather than overwriting unrelated work.

- [x] `../../scripts/catalogue_research_storage.py`: repeatable read-only
  catalogue of branch evidence, local datasets and installed-library deviations.
- [x] `research-storage-catalogue-2026-11-22.json`: branch/data/reference evidence.
- [x] `research-files-2026-11-22.jsonl.gz`: compressed per-file metadata/hash
  manifest, not a payload backup.
- [x] `research-datasets-2026-11-22.tsv`: generated full dataset index.
- [x] `git-research-archive-verification-2026-11-22.json`: streaming readback of
  existing Git archive parts/members and comparison to live original files.
- [x] `research-data-catalogue.md`: research families, retained evidence and
  preservation requirements.
- [x] `branch-review.md`: branch-by-branch disposition and worktree safeguards.
- [x] Extend `validation.md` with checks, coverage and explicit limitations.

Hash/manifests and documentation are not backups. Raw scientific outcomes,
negative results, unique scripts, installed-library edits and unpublished commits
remain preserved pending a separately approved cleanup with verified backups.

## Non-destructive APFS deduplication preparation

User requested the next archive/deduplication preparation step. No external disk
is mounted and laptop headroom is low; do not allocate a full archive here.
Investigate native copy-on-write clones, not hardlinks, on temporary copies only.

- [x] `../../scripts/prepare_apfs_dedup.py`: explicit-scope read-only candidate
  selection, native temporary-clone controls and bounded real-file probes. No
  original-file replacement or cleanup mode.
- [x] `apfs-dedup-plan-2026-11-22.json`: exact candidates, exclusions, metadata,
  qualifications and estimated (not promised) savings.
- [x] `apfs-dedup-plan-provenance-2026-11-22.json`: separately labelled opt-in
  qualification retaining identical Apple provenance attributes, never stripping
  them. The initial zero-candidate result remains preserved.
- [x] `apfs-dedup-preparation.md`: tested mechanism, protections, metadata effects
  and remaining approval/backup/readback gates.
- [x] Extend `validation.md`; validate generated evidence and links.

## Approved COW execution continuation

User requested proceeding with the described 73-file pilot, then the prepared
package only if verification and measured reclamation pass. Preserve every data
path/content and permitted metadata; inode/ctime/birthtime effects were disclosed.
No weights/environments/branches/unique scientific outputs may be removed.

- [x] `../../scripts/apply_apfs_dedup.py`: locked, journaled, fail-closed COW
  publication with per-file retained rollback clone and full fresh validation.
- [x] `../../tests/test_apfs_dedup_tools.py`: native transaction, failure,
  cancellation and retained-crash-copy tests on disposable fixtures.
- [x] Pilot journal and summary: exact 73 XML targets, postflight and measured space.
- [x] Conditional remainder journal and summary, only after pilot acceptance.
- [x] `../../scripts/verify_apfs_dedup.py`: read-only prefix/full-union postflight.
- [x] Full-scope postflight and aggregate result, retaining both protected stops.
- [x] Update preparation/catalogue/validation with actual results and limitations.

## Approved shared Python cache cleanup

User requested proceeding with the proposed cache-first pass (~6 GiB nominal).
Preserve local builds and environment references; do not remove environments,
research weights/results or use force to bypass active uv processes.

- [x] Cache reference/build inventory and preservation manifest under maintenance.
- [x] Preserve unclassified/modified cached builds outside managed cache where
  necessary; keep pip's existing local wheel store untouched.
- [x] Attempt supported `uv cache prune --ci` with manager locking; retain its
  timeout as a deferral (uv cleanup NOT completed). Approved pip HTTP cleanup passed.
- [x] Record measured reclamation, postflight, retained artifacts and limitations.

## Approved research-log retrospective pilot (2026-11-26)

User approved one archived-study write-up and independent restoration check before
any deletion proposal. No global skill install, board-wide migration, source-data
deletion, Git ref mutation or automatic commit is included.

- [x] Restore one study solely from pinned Git archive parts into a new directory;
  verify the manifest, every payload and the reported numerical outcome.
- [x] Write a retrospective experiment draft following the upstream template;
  retain missing execution metadata as unknown, never invent a run commit/date.
- [x] Document restoration instructions, custody gaps and deletion gates.
- [x] Test the restorer and validate documentation links and receipts.
