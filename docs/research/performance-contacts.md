# Interactions panel: selecting a contact

Selecting a row previously rebuilt every MUI row and repeated the chain,
type, filter and (when focused) partner scans. The panel now derives chains
and type counts together once per row array. Filter and partner results have
separate React memo dependencies because partner counts cover the entire
interface. A memoized row receives the original row object, selection flag
and plugin-dependent callback. Moving the selection normally rerenders only
the old and new selected rows. React still reconciles the list.

## Local Chrome measurements

Median synchronous click-to-React-commit time in milliseconds:

| PDB fixture | Visible rows | Before | After | Residues selected by Focus all |
|---|---:|---:|---:|---:|
| 1UBQ | 53 | 3.1 | 0.5 | 64 |
| 1A3N | 607 | 29.7 | 1.1 | 544 |

Headless Chrome 149.0.7827.54 on macOS, production React via esbuild,
Node 24.9.0. Each fresh page parsed `tests/fixtures/protein_context/<id>.pdb`
with Mol*, loaded the first model and ran the panel's normal interaction
calculation with default filters. For each of three pages per fixture and
revision, click 35 successive rows inside `flushSync`, discard the first five
clicks and take the upper median of the remaining 30 timings. The table gives
the median of those three page results. These timings exclude browser paint,
initial calculation and actual 3D viewer work. The harness supplied a real
asset manager and recorded viewer calls using stubs.

All six paired runs matched exactly on ordered visible row text and all 144
recorded calls per page (clear, select, focus and zoom for each click plus
Focus all). Each click selected exactly the intended row. Local evidence:
`tmp/perf3-contacts/{run.cjs,before.tsx,before.json,after.json}`. Run
`node tmp/perf3-contacts/run.cjs before` and then the same command with
`after` from the repository root while those local files are available.
`gui/src/lib/interaction-rows.test.ts` checks row identity, reversed pairs,
wildcards, case-sensitive focus, same-chain contacts and unfiltered counts.

No changes to Mol* computation, contact extraction, deduplication, refresh,
asynchronous completion or plugin disposal. The memoized data stays local
to the mounted panel. The benchmark did not exercise stale requests,
cancellation or plugin teardown.
