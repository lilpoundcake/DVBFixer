# Branch and worktree review

Snapshot: 2026-11-22, from the pinned catalogue ([external evidence](README.md#external-evidence): `research-storage-catalogue-2026-11-22.json`).
**No branches, tags, worktrees or remote refs changed.** The only prune command
was `git worktree prune --dry-run --verbose`; its “Removing” output was a preview.

## Recommended disposition

All eight branch tips in this snapshot matched both local upstream-tracking refs
and a read-only live `git ls-remote --heads origin` query. Earlier audit tips are
historical: main and the chemical branch advanced before this capture. There
were no branch-tip changes during the recorded scan; recheck before acting.

Counts below are commits reachable only from the pinned main vs only from the
branch. Cherry counts omit merges and indicate patch equivalence, not wholesale
scientific or API equivalence.

| Branch / pinned tip | Main-only / branch-only | Finding | Proposed action, not executed |
|---|---:|---|---|
| `main` / `ad560807` | 0 / 0 | Active product line, with separate ongoing working-tree edits | Keep. Do not overwrite/reset unrelated work. |
| `fix/ci-hydrogen-bond-geometry` / `0c55200a` | 7 / 0 | Ancestor of main; worktree registration stale | Candidate for local/remote branch deletion after confirming stale registration and preserving any independently recovered work. |
| `fix/python-steric-exclusions` / `219ba8ba` | 9 / 0 | Ancestor of main; worktree registration stale | Same: no unique commits need merging; prune metadata only after verification, then remove branch names if approved. |
| `fix/gui-workflow-usability` / `9501066e` | 3 / 0 | Ancestor of main, but sibling GUI worktree still exists and was observed hosting a Node/esbuild process | Branch is redundant; worktree is not automatically disposable. Stop only with approval, preserve ignored workspace files, then consider removing worktree/branch. |
| `research/openmm-upstream-report` / `a7d41f93` | 36 / 73 | Entire tip is an ancestor of `feature/chemical-reconstruction`; two cherry-equivalent patches in main, 71 not equivalent to main | Historical milestone branch, not another main merge candidate. Keep its exact commit/tag reference for upstream report; name can be retired after the containing branch and durable milestone are secured. |
| `feature/chemical-reconstruction` / `9abfd303` | 36 / 120 | 118 cherry-absent patches, two equivalent; 322 research/plan documents differ from main; contains upstream-report history | Keep as independent active research. Do not merge 120 commits just to reduce branch count; private API/protocol/production and version reconciliation need separate review. |
| `feature/portfolio-bundle-publication` / `3e0bbe23` | 14 / 1 | One genuinely distinct WIP patch; checked out in nested main `tmp/` worktree | Keep pending a focused review/merge-or-archive decision. Preserve untracked experiment outputs first. |
| `research/mac-reconstruction-real-gaps` / `fd48788f` | 4 / 4 | Three nonmerge cherry-absent patches plus a merge; 33 research/plan document differences, including unique archived scientific payloads | Retain as an evidence archive or secure an immutable archive ref first. Do not drop it as a duplicate of main. |

Thus **eight branch names can eventually become four** by retiring the three
merged fix names and the upstream-report milestone name, subject to the
worktree/ref safeguards. This is organizational cleanup, not tens of GiB of disk
reclamation. An immutable milestone tag may still be desirable; none was created.

## Unique work that must not disappear

### Portfolio WIP is code, not just notes

Commit `3e0bbe23f1dd05bfa0f4d9d7264d4788c5799728` changes 14 files (800
insertions, 21 deletions), including `portfolio_anchors.py`, contract/evidence/
publication changes, a research repair script and tests. Its continuation
documents moved-anchor private portfolio work. It is not proven equivalent to
main by the existence of earlier generated-only P2 publication there.

The registered worktree is `tmp/composed-input-preparation-worktree/`; about
1.58 GiB of catalogued payload exists underneath it, largely untracked run data.
Keeping the commit alone does not preserve those runs. Separate source integration
from archive/preservation of the outputs; do not recursively remove main `tmp/`.

### Chemical research remains independent

Tip `9abfd3034cacda647a095b32e059c727ffc19eab` contains the chemistry-authority
research sequence, upstream diagnostic history, comparator results and the
constructor-free CD-only closure diagnosis. Research results preserve refusals,
native-RMSD worsenings and policy-specific denominators; integration into main
would require explicit source/protocol/version/qualification decisions.

The sibling branch worktree can look clean while its nested detached
`tmp/pdbfixer-research/pre-stereo-baseline-01` worktree is dirty. In this snapshot
the latter has 118 changed/untracked research documents plus other status entries.
The catalogue records paths/hashes and diff statistics, not a restorable copy.
Do not remove the parent, drop the detached HEAD, or assume branch publication
backs up those edits.

### Mac reconstruction holds scientific archives

Tip `fd48788fc60a2d4cdfb328c73545d21137cbfc6c` holds the ten verified split
archives and their per-original-file manifest. The
archive readback ([external evidence](README.md#external-evidence): `git-research-archive-verification-2026-11-22.json`) passed all
12,489 files. Preserve this commit via an approved durable ref/archive copy before
retiring the branch or its exact local experiment copies. Do not rewrite expected
hashes or relabel historical refusals while consolidating notes.

### Upstream milestone is contained, not obsolete evidence

All commits at `a7d41f936eb672eb6c7941c6ad631c3eef9f386c` are reachable from the
chemical branch. Its name can be archived without losing commits as long as that
reachable history remains secured. Retain the technical appendix, portable
reproducer, negative controls and human-review/publication gate; no issue was
filed by this audit.

## Worktree actions requiring separate approval

* Three registrations point to missing former gitdir locations. The dry run also
  identified `.git/worktrees/.DS_Store` as invalid metadata. Pruning registration
  metadata does not delete branch commits or yield meaningful storage savings.
* `dvbfixer-gui-usability/` is a real worktree, not stale metadata. Inspect ignored
  projects/artifacts and current processes as well as clean Git status.
* Main `tmp/merge-five-20261110/` is another detached registered worktree with
  untracked `tmp/`; retain that data before removal.
* Never force-remove dirty or nested worktrees, reset ongoing changes, or assume
  a historical `portfolio-worktree.tar.gz` includes current files.

Before executing any branch change, refresh ancestry and patch checks against
the intended current main, inspect status/ignored files, preserve untracked and
detached work, secure unique refs/evidence, and obtain approval for local versus
remote deletion separately. No blanket merge or destructive command is needed
to complete this review.
