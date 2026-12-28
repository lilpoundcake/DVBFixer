# Research data preservation catalogue

Inspection date: 2026-11-22. **No deletion in this pass.** The earlier approved
Boltz archive-only cleanup is documented [separately](storage-cleanup-batch-1.md).
This catalogue supersedes treating the proposed 20 GiB batch as ready to execute.
Subsequently approved [COW execution](apfs-dedup-execution.md) recovered ~8.5 GiB
without removing scientific paths/content; the catalogue below remains the
pre-compaction inventory and preservation classification.

## Evidence and coverage

* Research/storage JSON ([external evidence](README.md#external-evidence): `research-storage-catalogue-2026-11-22.json`): all eight
  local branches at pinned commits, narrative references, 168 local dataset
  groups, worktree state, duplicate-byte analysis and installed-package checks.
* Per-file manifest ([external evidence](README.md#external-evidence): `research-files-2026-11-22.jsonl.gz`): 282,659 records;
  225,521 files content-hashed, covering 34.93 GiB. It stores paths, identity,
  size and hashes, **not file contents or a backup**. No unstable hashed files
  or filesystem-read errors were recorded.
* Dataset table ([external evidence](README.md#external-evidence): `research-datasets-2026-11-22.tsv`): compact index of every group,
  with allocation, hash coverage and textual-reference counts.
* Git archive readback ([external evidence](README.md#external-evidence): `git-research-archive-verification-2026-11-22.json`): full
  part-hash, gzip-trailer and tar-member verification for ten archived studies.
* [Branch recommendations](branch-review.md): merge/patch/containment analysis,
  worktree blockers and proposed disposition. No refs changed.

Inspected local data roots: main `tmp/`, `.artifacts/`, `test/`, `models/`,
`dvbfixer/`, `gui/structures/`, `tests/fixtures/`, `FF/`; plus the sibling research
checkout's `tmp/` and `docs/`. Nested worktrees are included as data, without
checking out branches. All local branch trees were enumerated. Dependency caches,
Git object stores and venv/conda descendants are excluded from scientific-payload
hashing; their sizes/manifests are addressed by the earlier storage audit and
separate package checks. The JSON lists excluded subtrees explicitly.

This is a complete **mechanical inventory of those scoped roots**, not an expert
review of every scientific JSON field, a scan of every directory on the laptop,
or a claim that every experiment is independently reproducible. Allocations are
per group, exclude directory metadata and can share storage. Do not sum them into
a guaranteed disk-space saving.

## Research families and what must survive

Paths below are local datasets, not deletion commands. `research:` means the
sibling `../dvbfixer-pdbfixer-research/`; other paths are relative to main.

| Family / largest local datasets | Scientific role and preservation requirement | Primary interpretation |
|---|---|---|
| `research:tmp/pdbfixer-research/` (~12.48 GiB) and `research:tmp/hydrogen-postflight-contract-01/` (~1.21 GiB) | PDBFixer/OpenMM stereochemistry, hydrogen initialization, minimizer-path and attribution controls. Preserve source structures, start/end states, System XML/checkpoints, RNG/coordinate custody where present, native traces, declarations, failures and independent audits. A portable reproducer does not by itself replace the larger causal evidence. | Chemical-reconstruction and upstream-report branch documents, pinned in the branch JSON; see [upstream appendix](https://github.com/lilpoundcake/DVBFixer/blob/a7d41f936eb672eb6c7941c6ad631c3eef9f386c/docs/research/openmm-upstream-technical-appendix.md). |
| `research:tmp/chemical-reconstruction-*` (multiple 0.1–0.44 GiB groups) | Private chemistry-authority, graph construction, heavy/H conditioning, PRO port projection, comparator and closure-diagnosis lineage. Preserve frozen protocols/ledgers, all original parents, source-bound requests/authorities, rejected cases, rounded/raw stages and constructor-free readbacks. Do not replace earlier refusals with later-policy passes. | [Pinned handoff](https://github.com/lilpoundcake/DVBFixer/blob/9abfd3034cacda647a095b32e059c727ffc19eab/docs/plans/chemical-reconstruction-handoff.md) and [CD-only diagnosis](https://github.com/lilpoundcake/DVBFixer/blob/9abfd3034cacda647a095b32e059c727ffc19eab/docs/research/chemical-reconstruction-closure-diagnosis.md). |
| `tmp/mac-real-gap-continuation-2026-11-12/` (~6.11 GiB), `tmp/mac-real-gap-continuation-2026-11-14/` (~0.38 GiB) | Real-gap reconstruction, assembly/context, source-preparation and anchor/mobility investigations. Keep original input vs repaired input, exact masks, admission refusals, native proposals, bounded refinements, failures and validation. These directories are **not covered wholesale** by the older ten-study archive. | [Pinned follow-up](https://github.com/lilpoundcake/DVBFixer/blob/fd48788fc60a2d4cdfb328c73545d21137cbfc6c/docs/research/mac-real-gap-continuation-2026-11-12.md). |
| `tmp/anchor-calibration-2026-11-14/` (~2.52 GiB), anchor/portfolio studies | Preserve declared ceilings, unchanged observations, exact-name/symmetry comparisons, defective-source strata, selection budgets, donor lineage, failed trials and readbacks. Sensitivity measurements and post-hoc portfolios do not authorize broader movement or new public qualification. | [Calibration](../research/gap-portfolios-and-anchor-calibration.md), [P2 publication](../research/portfolio-publication-and-anchor-symmetry.md); unique moved-anchor continuation stays on the portfolio branch. |
| `tmp/composed-input-preparation-worktree/` (~1.58 GiB catalogued payload) | Registered worktree plus retained portfolio/composed-preparation experiments. Source branch has a unique 800-insertion-class WIP commit; untracked `tmp/` is not backed up by that commit. Preserve both code and experiment custody before any worktree removal. | [Branch review](branch-review.md); do not classify the whole directory as a temporary cache. |
| `tmp/real-complex-cc94-2026-11-06/` (~0.65 GiB), `tmp/mac-reconstruction-2026-11-11/` (~0.25 GiB), `tmp/mac-reconstruction-comparison-2026-11-11/` (~0.18 GiB), `tmp/1HE8-*`, joint-gap pilot | Earlier actual checkpoint/reconstruction comparisons, multi-gap contexts, motif/conditioning experiments and negative outcomes. Ten selected studies already have verified Git archives; preserve the archives and immutable ref before retiring exact local copies. | [Archived evidence README](https://github.com/lilpoundcake/DVBFixer/blob/fd48788fc60a2d4cdfb328c73545d21137cbfc6c/docs/research/evidence/mac-reconstruction-2026-11-12/README.md). |
| `tmp/1non-*`, `tmp/framedipt-2026-11-19/` (~0.45 GiB), `tmp/idpforge-2026-11-19/` and other backend controls | Reconstruction context/placement and alternative-engine exploration. Preserve technical failures separately from accepted geometry; never treat setup success or a changed input projection as structural accuracy. Unarchived results need run-level preservation decisions. | [Pinned experimental handoff](https://github.com/lilpoundcake/DVBFixer/blob/fd48788fc60a2d4cdfb328c73545d21137cbfc6c/docs/plans/experimental-structure-completion-handoff.md). |
| `.artifacts/apple-cc94/`, `.artifacts/apple-diffusion/`, `.artifacts/apple-cc89/`, `.artifacts/protein-complex-gaps/` | Mixed runtime/source/checkpoint and sampling evidence, including historical frozen replay. Separate downloaded weights from run artifacts; cc89/cc94 are not interchangeable. Refined geometry passes do not establish good raw/native proposals or broad qualification. | [cc94 integration](../../deploy/protpardelle-1c/cc94.md), [cc89/Protenix comparison](../research/9cqd-protenix-cc89-comparison.md). |
| `.artifacts/diffusion-confirmatory-cohort/` (~0.91 GiB) | Cohort downloads, inputs and outcomes. Automated exact path-prefix matching found no narrative association; that is a documentation gap, **not evidence of dispensability**. Investigate its own declarations and relate it to confirmatory notes before deleting anything. | [Confirmatory results](../research/diffusion-confirmatory-results.md), [materialization](../research/diffusion-confirmatory-materialization.md); association needs explicit confirmation. |
| `.artifacts/probe-xtb/` (~1.02 GiB catalogued payload), installation smokes, `tmp/licensing-audit-2026-10-31/` (~0.67 GiB payload) | Installation/optional-tool/platform and licensing evidence, including failures. Preserve exact versions, platform gates and owner decisions. Distinguish historical xTB research from current installation defaults. Vendor downloads/credentials are not freely redistributable research artifacts. | [Probe follow-up](../research/probe-xtb-followup.md), [license audit](../research/third-party-license-audit.md). |
| `test/`, `tests/fixtures/`, `FF/`, `gui/structures/projects/` | Local experiments, canonical source inputs, user force fields and workspace projects. Preserve unmatched PDB/FASTA, provenance, input/output roles, chain case/insertion codes and source-bound sidecars. Workspace projects and untracked force fields are user material. | [Initial source comparison](storage-audit-2026-11-22.md), [fixture provenance](../../tests/fixtures/README.md). |
| `tmp/branch-cleanup-20261117-114245/` (~0.18 GiB), `tmp/merge-five-20261110/`, GUI acceptance runs | Prior safety archives, detached worktrees and GUI evidence. Establish archive contents/currentness and preserve untracked files. Browser profiles can contain credentials and must not be published as scientific evidence. | Current worktree records in the JSON catalogue; previous backup existence alone is not restore proof. |
| `.artifacts/mac-reconstruction-2026-11-11/assets/`, its `envs/`, `models/`, local `dvbfixer/` | Downloads and executable environments, not the scientific outcome corpus. They are potential space trade-offs, but deleting them disables corresponding workflows until restoration. Keep modified engine clones and full installation receipts separately. | [Large-batch proposal](storage-cleanup-batch-2.md), recovery checks ([external evidence](README.md#external-evidence): `storage-recovery-check-2026-11-22.json`). No second-batch approval has been given. |

### Important scientific distinctions

The chemical branch's PRO mask comparison is nine dependent mask cells on three
source systems, not nine independent proteins. The two original CD-only failures
and earlier native-RMSD worsenings must survive. The closure diagnosis is
constructor-free analysis, not nine new coordinate proposals or a production fix.
Public completion, chemistry-generalization and licensing gates remain separate.

For upstream OpenMM work, preserve the unsuccessful oversized-force controls as
well as the representable-force witness and platform controls. The technical
appendix explicitly still needs a human-written/reviewed opening under upstream
policy; a preserved draft is not a submitted issue or a validated dependency fix.

## Verified existing archives

At commit `fd48788fc60a2d4cdfb328c73545d21137cbfc6c`, ten studies contain
**12,489 archived files**. All ordered part sizes/hashes, gzip trailers and member
sizes/hashes verified; every corresponding local file matched. These exact local
files account for **1.392 GiB** of single-linked regular-file allocation.

The 26 otherwise uncovered local files were all `.DS_Store` metadata. The original
archive declaration also excludes browser profiles, symlinks and host/cache
metadata; those exclusions are not archival coverage. Do not export credentials
or infer that every other `tmp/` study was preserved in these archives. No new
filesystem extraction/restore was performed; readback streamed directly from Git
without allocating another multi-GiB copy.

Before future deletion of exact local scientific copies, retain a durable ref
and independently recoverable Git/archive copy, then recheck current hashes.
Deleting the sole archive-holding branch without another retained ref risks
eventual object garbage collection. No branch/tag/bundle was changed here.

The [2026-11-26 research-log pilot](research-log-pilot.md) subsequently restored
all 32 files of `joint-gap-pilot-1HE8-v1` solely from this pinned archive, verified
every payload and tied its negative result to original report fields. No local
study was deleted. It is a same-laptop extraction test, not off-host recovery or
scientific replay; execution date/commit gaps remain explicit in the draft.

## Exact byte duplication: substantial, but not automatic deletion

The scoped hashed corpus contains **18,078 nonempty equal-content groups with
multiple distinct inodes**. Their theoretical duplicate allocation is
**14.10 GiB**. Examples include repeated System XML, parent requests, sampler
traces and identical structural inputs across control arms.

This is not 14 GiB of dispensable experiments. Identical bytes can fulfill
different declared roles in independent runs; removing a donor/source/trace path
can invalidate publication, replay or custody even if another copy exists.
APFS clones and links outside this inventory also prevent treating this figure
as promised reclaimable storage.

**Never hardlink these files blindly.** Strict bundle readers require single-link
payloads, and mutable experiments must not start sharing writes. Future options:

1. Verified content-addressed **cold archives** with complete per-path manifests;
   restore original paths and independent files before replay/readback.
2. Investigate APFS copy-on-write cloning for frozen identical files: separate
   inodes and isolated writes are required, with metadata/custody and independent
   bundle readback checked. This is a proposal, not an implemented/qualified
   deduplication operation.
3. Retire fully archived local studies only after restore/ref-preservation gates.

Creating a new full backup on this nearly full laptop is not safe. Use an approved
external destination, or design bounded, separately verified batches; no original
may be discarded merely because a manifest or checksum was written.

Follow-up: [APFS COW preparation](apfs-dedup-preparation.md) passed native controls;
the subsequently approved [execution](apfs-dedup-execution.md) compacted all
9,001 selected copies without removing their paths or changing content hashes.
Complete postflight rehashed 11,507 canonical/target files and passed. Observed
space recovery was ~8.5 GiB, not the 14.10 GiB corpus-wide theoretical figure.
The older allocation/inode tables are pre-COW snapshots, **not remaining physical
savings estimates**; APFS shared blocks can still appear in per-file `st_blocks`.
Old/new filesystem identities remain documented in journals, not silently
substituted into historical scientific evidence. Hardlinking remains prohibited.

## Installed-library changes and unresolved coverage

All **98,973 hashed RECORD entries** in the three experimental venvs matched;
there were no missing/modified hashed package entries or record-read errors.
Unlisted non-bytecode site-package files were just `_virtualenv.py` and
`_virtualenv.pth`, identical across all three environments; their hashes are kept.
There are 317 unhashed RECORD entries. This does not attest to original installer
authenticity, base-interpreter packages, future availability or successful exact
recreation. Modified editable engine sources remain a separate preservation gate.

Across 545 unique committed narrative blobs, 14 exceeded the 2 MiB reference-scan
limit. Dedicated archive readback separately handled the large archive manifest.
Text scanning found 155 `tmp/`, `.artifacts/` or `test/` path prefixes; 85 were
absent in both inspected project roots. Some belong to Linux/other-host evidence,
retired paths or illustrative examples. Absence is an unresolved-location label,
not proof of lost data or approval to delete the notes. See individual prefixes
in the JSON before asserting an experiment has a local backup.

The detached `pre-stereo-baseline-01` worktree has **118 changed/untracked research
documents**, inventoried separately from committed branch documents. File hashes
are not copies of those edits. Preserve this working state before removing the
sibling research tree, even if its top-level branch is clean.

## Readiness for actual cleanup

The catalogue pass itself performed no cleanup. The separately approved COW
scope is now complete; any further proposal must name exact files, preserve
scientific lineage and local edits, provide independently verified archive/restore
evidence, and state the actual lost offline capabilities. Separate downloaded
resources from results, and treat unclassified groups as **preserve** by default.
