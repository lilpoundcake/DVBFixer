# WP7: managed job history reads

On Darwin 25.6.0 arm64 with Node 24.9.0, listing 1,000 completed jobs
took about **6% less median time** in two local comparisons against `187f78c`.
Times in milliseconds per `listManagedJobs` call:

| First variant in alternation | Baseline median | Updated median | Baseline p95 | Updated p95 |
| --- | ---: | ---: | ---: | ---: |
| Baseline | 58.71 | 55.14 | 62.24 | 58.33 |
| Updated | 65.28 | 61.29 | 107.41 | 66.36 |

## Method and scope

Bundle each `gui/server/managed-jobs.ts` with the GUI's esbuild
(`--bundle --platform=node --format=esm`). Load both modules in one Node
process. Create one synthetic `projects/Example` with a minimal manifest
`{"id":"stable"}` and 1,000 `runs/job_<uuid>/job.json` files containing
successful diagnose records with creation times one second apart. Alternate
which module runs first in each pair. Discard five warmup pairs, time 31
pairs with `performance.now()`, and check every full result against the
expected descending records outside the timer. Report sorted observations
16 and 30. Repeat in a fresh process reversing the initial order. Local
scratch: `tmp/performance-wp7/bench.mjs` and `{before,after}.mjs`.

The cached workspace path still requires a directory, device and inode match.
This avoids a recursive `mkdirSync` on each cache hit. Misses still create
the projects root and resolve the stable ID via manifests. Job reads now open
the record directly, mapping `ENOENT` to 404 and propagating other read and
parse failures to the caller. Listing still skips unreadable entries. For
this warm history, one listing avoids 1,001 parent creation calls and 1,000
record existence probes. No job contents or authorization decisions are cached.
Quota scans, ACL filtering, cancellation markers, leases and writes are unchanged.

## Verification and limits

From `gui/`, `npm test -- server/workspace-api.test.ts server/managed-jobs.test.ts`
passed 58 tests, including a new case for unpublished records, a moved workspace
and a malformed replacement. Existing coverage includes ACL-filtered pagination
and active job handling.

These are warm local synchronous reads. Tail latency varied substantially.
The benchmark excludes HTTP, ACL enumeration, active jobs and quota scans.
The monitor still reads all history before paging. Next measure event-loop
delay and full monitor latency across many workspaces during concurrent job
completion and cancellation, including cold storage, before considering an index.
