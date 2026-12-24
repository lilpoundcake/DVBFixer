# Pairwise alignment in a Web Worker

The Alignment panel runs `alignSequences` inline below 250,000 residue
pairs (`lengthA × lengthB`). At or above that threshold the panel shows
“Aligning chains…” and sends two strings to a dedicated Vite module worker.
Both paths use the same scoring, traceback and annotation code. The panel
still builds the residue maps from the currently selected chains. Identical
sequences can share the result even when residue numbering differs.

Each effect owns its worker. Changing the sequence pair or closing the panel
terminates outstanding work. Cleanup suppresses queued callbacks, and the
render checks request identity before showing scores or interactive columns.
If worker creation, loading or message transport fails, the panel schedules
the original calculation on the main thread. Cleanup can cancel this fallback
until it starts; once running, it blocks. Computation errors returned by the
worker are displayed without retrying the calculation.

## Browser measurement

Local macOS, headless Chrome 149, production Vite 6.4.6 build. A small
browser harness imported `startAlignment` and `alignSequences` and served
the same `alignment.worker-D8k9v_ep.js` asset as the GUI build. For each
length, repeat `ARNDCQEGHILKMFPSTWYV` and `ANRDCQEGHILKMFPSTWXY` to length.
Run the direct call then a fresh worker five times, checking the complete
serialized result each time. Use `performance.now()` around the direct call,
worker dispatch, and dispatch through result comparison. Count callbacks
from a 4 ms interval during the worker trial. Medians include the first run.

| Residues per chain | Direct (ms) | Dispatch (ms) | Worker total (ms) | Timer callbacks |
|---:|---:|---:|---:|---:|
| 200 | 1.1 | 0.1 | 5.6 | 1 |
| 500 | 5.1 | 0.1 | 11.7 | 2 |
| 2,000 | 70.8 | <0.1 | 79.3 | 19 |

All 15 results matched. The 200-residue trial forced worker dispatch to
measure startup overhead; the panel keeps this case inline. The threshold
leaves headroom for rendering within a frame as the matrix grows. The
benefit is responsiveness during computation; elapsed time increased.
Traceback memory remains quadratic. These timings exclude the residue grid
and viewer rendering. Other browsers and devices may have different costs.

The browser also mounted a React hook probe: 500 residues completed, 2,000
went pending, 501 replaced it and completed, and 20 rendered immediately.
Neither pending render showed the previous score. Local scratch evidence:
`tmp/perf2-web/{benchmark.js,run.mjs,chrome.json}`.

## Verification

From `gui/`, `npm run typecheck`, `npm run build:client` (scratch output),
and `npm test -- --run` passed (541 tests). The focused invocation
`npm test -- --run src/hooks/usePairwiseAlignment.test.ts src/lib/alignment.test.ts`
passed 13 tests, covering the threshold, cancellation, late callbacks,
failure handling and existing alignment semantics.
