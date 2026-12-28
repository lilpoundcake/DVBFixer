# Research-log archival pilot

Date: 2026-11-26. Scope approved: one retrospective write-up, archive restoration
and numerical-source checks before any deletion proposal. **No cleanup performed.**

## Outcome

The [1HE8 experiment draft](joint-gap-1he8-experiment-draft.md) captures the
negative seed-7 joint-gap result and points each reported measurement to an
archived JSON field. **32 files / 16,480,579 payload bytes** were restored from
Git alone and independently rehashed. The original study directory was not read
by the restorer. A separate subsequent comparison found all 32 current local
counterparts equal to the manifest; that comparison was not the restoration source.

The draft uses the upstream experiment template but is deliberately not admitted
to a formal board: the earliest run date and execution commit are unresolved.
The archive commit contains evidence, not necessarily the exact code that ran.
No ID was assigned by hand, thresholds were not backdated, and no findings were
promoted beyond their one-seed scope. Full initialization and machine-wide skill
installation were not performed; `AGENTS.md`, Git hooks and refs are unchanged.

## Restore and inspect

Run from the repository root. Choose **new, nonexistent** destination and receipt
paths; their parents must already exist. The default study is this 1HE8 pilot.
The restorer pins the archive commit and manifest SHA-256 in reviewed source,
verifies ordered part hashes, rejects traversal/links/unlisted or duplicate files,
and rereads all restored payloads. It never executes archived source.

```bash
python3 -B scripts/restore_research_study.py \
  --destination .artifacts/research-log-1he8-review-new \
  --receipt .artifacts/research-log-1he8-review-new-receipt.json
```

The retained first restoration is at
`.artifacts/research-log-1he8-restore-2026-11-26/tmp/joint-gap-pilot-1HE8-v1/`.
Its receipt ([external evidence](README.md#external-evidence): `research-log-pilot-restore-2026-11-26.json`) records every path,
size and SHA-256. The restorer intentionally caps total payload at 128 MiB for
this pilot; larger studies need a bounded streaming implementation, not more
RAM allocated implicitly. Failed writes leave the new destination for inspection.

Inspect the reported counts without accessing live `tmp/`:

```bash
python3 -B - <<'PY'
from collections import Counter
from pathlib import Path
import json
root = Path('.artifacts/research-log-1he8-restore-2026-11-26/tmp/joint-gap-pilot-1HE8-v1')
final = json.loads((root / 'final-verification.json').read_text())
trace = json.loads((root / 'seed-7/trace.json').read_text())
print({k: trace[k] for k in ('sample_invocations', 'ode_updates', 'tokens', 'generated_atoms')})
print('pair_geometry_passed:', final['pair_geometry_passed'])
print('global_all_l:', final['global_all_l'])
print(Counter(item['category'] for item in final['remaining_pair_findings']))
PY
```

Expected: 1 call, 500 updates, 155 tokens, 201 generated atoms; pair geometry false,
global all-L true; one angle finding and five clashes. This checks the provenance
of reported numbers, not the geometry algorithm or checkpoint reproducibility.

## Custody and deletion gates

Archive custody: commit `fd48788fc60a2d4cdfb328c73545d21137cbfc6c`, directory
`docs/research/evidence/mac-reconstruction-2026-11-12/`, manifest SHA-256
`68abe2b2969bc24f1c7aef492483db6af72d06cba762968cbed9de90bb2fa3b6`.
This directory is not in the current checkout; use Git objects, not a working-tree
path that happens to have the same name. One part holds this study:
`joint-gap-pilot-1HE8-v1.tar.gz.part001`, 1,973,008 bytes, SHA-256
`539ccc6f11a3c98f91546eae6cc1fb1b9af326f445f8ae81cfaf75cf92cb9b71`.

At inspection the archive commit was held by local refs
`research/mac-reconstruction-real-gaps` and
`origin/research/mac-reconstruction-real-gaps`. The latter is a local
remote-tracking ref, **not proof of a currently reachable independent remote
backup**. No tag, push or branch deletion was performed.

The restore is on the same laptop. It validates extraction but is not an
external-disk/off-host restore qualification. Nothing has been deleted and **no
space savings are claimed**; the retained restoration adds about 15.72 MiB logical
payload. APFS shared extents prevent inferring actual future savings from this.

Before removing any local scientific copy:

1. Preserve an independently recoverable archive and a durable ref; verify recovery
   from that independent copy, not just this repository's object store.
2. Recheck current paths/hashes and any new unarchived files, links or active users.
3. Preserve negative results, provenance snapshots and all report dependencies;
   identify external runtime/weight dependencies rather than claiming full replay.
4. Approve exact deletion targets separately; documentation is not deletion consent.

## Validation and next scope

Native stdlib restorer tests cover successful readback, unsafe paths, archive links,
missing/extra/duplicate members, wrong sizes/hashes and existing-destination refusal.
All **13 tests** passed. The audit receipt ([external evidence](README.md#external-evidence): `research-log-pilot-audit-2026-11-26.json`)
records the checked claims and provenance gaps. The archived final/trace/summary
counts agree; visual-review
structure hashes and both saved code-snapshot hashes match their declarations.
Ruff was unavailable in the current Python interpreter; no package installation
was attempted for this documentation/stdlib pilot. No scientific suite was run.

The skill is useful as a results/provenance layer, but cannot replace preservation.
This pilot exposes why metadata admission must remain distinct from readable
retrospective summaries. Next, resolve its date/code gaps before formal record
admission, then use the same approach for a larger already-archived comparison.
The six-GiB real-gap continuation remains an inventory/archive-design task, not a
deletion candidate established by this small pilot.

Related: [research catalogue](research-data-catalogue.md),
[validation](validation.md), [approved checklist](docs-plan.md).
