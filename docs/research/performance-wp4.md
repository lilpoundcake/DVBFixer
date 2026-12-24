# WP4: GUI alignment performance

Local synthetic investigation on Apple M3 Pro, macOS arm64, baseline `187f78c`.
Calculation and rendering were measured separately. The GUI already memoizes
the alignment by chain choice, so a hover does not usually run the aligner.

## Pairwise calculation

`gui/src/lib/alignment.ts` now keeps two rows per score state in Float64 arrays
and one byte per traceback state per cell. For lengths `m` and `n`, the typed
array payload is `48(n+1) + 3(m+1)(n+1)` bytes, excluding row objects and
other JS overhead. The old implementation stored six full JS number matrices.
The recurrence, operand order, orientation, gap costs, boundary conditions,
tie precedence and annotation rules are unchanged. Traceback storage and
calculation time remain quadratic for equal lengths.

Node 24.9.0, esbuild bundles, `performance.now()` around `alignSequences`,
default penalties. Median milliseconds over 11 calls per version per size,
alternating order after an equivalence check and three warm-up rounds.

| Residues per chain | Baseline | Rolling scores |
| ---: | ---: | ---: |
| 120 | 0.76 | 0.51 |
| 300 | 4.35 | 2.80 |
| 600 | 18.42 | 12.65 |
| 1,000 | 52.35 | 31.90 |
| 2,000 | 215.88 | 132.07 |

Inputs used uniform draws from `ARNDCQEGHILKMFPSTWYV` (32-bit LCG seed 42,
multiplier 1664525, increment 1013904223, upper bound exclusive). For each
length in order, draw A, then independently redraw each letter with probability
0.2. Keep the mutated first half, substitute `AGT` at the midpoint and copy
the remaining suffix from A. Delete five letters at floor(length/3) and append
`KQSMP`. Each size used one pair repeatedly. Local load, JIT and GC can vary;
the focused tests ran concurrently with the timing harness.

Separate memory control: a fresh Node process aligned `ACDEFGHIKLMNPQRSTVWY`
repeated 100 times against a copy with every C changed to A. Median whole
process peak RSS (`process.resourceUsage().maxRSS`, three processes per
version) was 440.9 MiB before and 66.3 MiB after. This includes Node startup
and allocator overhead; browser memory and application-wide gains are unknown.

Complete results matched the baseline on the timed inputs and 10,000 more
seeded pairs (independent lengths 0–39, alternating `AB` and `ZX?ABW*QCV`,
cycling open/extend through 0/0, −11/−1, −1.5/−0.25, −3/−1 and −0.7/−0.2).
Committed regression cases cover both empty boundaries, repeated-letter ties,
fractional extensions in either direction, ambiguous symbols, annotations and
trimmed identity. The focused run passed 19 tests across `lib/alignment`,
`lib/homology-alignment` and `ui/alignment`; the new test and its imports
also passed standalone TypeScript checking.

## Rendering

Headless Chrome 149.0.7827.54 with production React/MUI and the project
theme. A local harness extracted `AlignmentView`, `NumberRow`, `Cell` and
`buildColumnMap` from `AlignmentPanel.tsx`. For Homology it extracted the
actual per-column Tooltip/button mapping from `HomologyPanel.tsx` into a
synthetic flex row. Timings include `flushSync` and a forced layout read.
Each case used three new roots with five successive updates per root.

| View | Columns | Median mount (ms, 3) | Median update (ms, 15) |
| --- | ---: | ---: | ---: |
| Pairwise | 100 | 14.9 | 5.9 |
| Pairwise | 300 | 39.0 | 17.7 |
| Pairwise | 1,000 | 129.1 | 57.6 |
| Homology, 4 rows | 300 | 116.7 | 58.4 |
| Homology, 8 rows | 600 | 459.3 | 226.5 |

The target repeated the same 20-letter motif as the memory control. Other
rows replaced C with a gap. Pairwise updates moved hover one column at a
time with precomputed column maps; Homology moved one selected column in
one template with synthetic comparison flags. These measure synchronous
render work only, excluding paint, real event dispatch, the surrounding
panels, Mol* and scientific computation. No rendering code changed.

As a browser calculation cross-check, the memory-control motif and C→A
substitution gave baseline/updated medians of 3.4/1.9, 33.5/18.3 and
125.7/66.6 ms at 300, 1,000 and 2,000 residues respectively (same alternating
timing protocol). Both Chrome runs emitted complete DOM results but required
termination during browser shutdown; the calculation harness hit its 30 s
process timeout. Scratch scripts and outputs are local to `tmp/performance-wp4`.

## Pairwise hover follow-up

`AlignmentPanel` now memoizes 60-column blocks. A hover updates only the
previous and current blocks. New selection sets, handlers and column maps
still reach every block. Repeated movement inside a cell reuses hover state.

The production React harness compared `4c1cea8` with this change in headless
Chrome, with stable callbacks and column maps. Median synchronous update
times in milliseconds across three roots (15 within-block and six cross-block
updates per size):

| Columns | Within block | Across boundary |
|---:|---:|---:|
| 100 | 6.3 → 3.3 | 6.2 → 5.4 |
| 300 | 16.5 → 2.8 | 17.7 → 6.2 |
| 1,000 | 57.8 → 2.9 | 59.6 → 8.4 |

The harness checked the highlighted residue, a subsequent selection and
mouse down/up callbacks across zero-based columns 60 and 59. Both versions
returned complete DOM measurements before the Chrome shutdown timeout.
Initial mount at 1,000 columns remained about 130 ms. This isolated check
excludes Mol* synchronization and paint. Local script: `tmp/performance-wp4/hover.cjs`.

## Homology drag preview follow-up

`HomologyAlignment.tsx` memoizes individual residue buttons and annotation
strips. Row-level mouse and keyboard activation handlers use the current
selection and row identity. The panel still computes mask ownership across
all templates, so changing an earlier row can update later priority tooltips
and stripes. Every column retains its button, MUI tooltip and keyboard focus.

Headless Chrome 149.0.7827.54, production React/MUI, project theme, baseline
`6b151cf`. A local esbuild harness extracted the alignment group JSX from
both panel versions, with stubbed surrounding controls and viewer callbacks.
One target and nine templates each used `ACDE-FGHIK` repeated 60 times.
All masks started full. The first preview replaced the first template's
mask with non-gap columns in `[0,10)`, changing ownership across many rows.
Eight further previews advanced the exclusive end one column at a time,
including one gap. Each render used `flushSync` and a forced layout read.
Three mounts per version in one root, unmounting between runs, in order
old/new/new/old/old/new. Times are medians in milliseconds.

| 600 columns × 10 rows | Samples per version | Baseline | Updated |
|---|---:|---:|---:|
| Mount | 3 | 670.0 | 596.0 |
| Replace full mask | 3 | 357.4 | 238.7 |
| Incremental preview | 24 | 341.5 | 8.0 |

Both versions exposed 4,860 selectable residues at 16 × 22 px and matched
on sampled Ctrl-mousedown, held-button mouseover, zero-detail click and
case-sensitive `d`/`D` priority labels. A separate synthetic event run
used the panel's `beginSelection` and called drag finish directly. Both
versions committed `[0,1,2,3,5,6,7]` after a drag, `[0,1,6,7]` after reverse
Ctrl-drag, `[3]` after keyboard-style activation and `[3,5,6]` after Shift
extension. Clicking gap 4 moved the anchor without another commit. Chrome
returned complete DOM output for this extra run but hung during shutdown
and required termination. The timed section excludes event
dispatch, paint, Mol* synchronization and persistence. Mount and widespread
mask changes remain expensive. Local harness and measurements:
`tmp/performance-homology/bench.cjs` and `results.json`.

## Homology viewport

The horizontal scroll container shares one half-open range across the
consensus, comparisons and residue rows. It includes at least one extra
16-column block on each available side. All strips retain full width.
The first render assumes 1,024 px and mounts up to 12 rows, then measures
the panel. An IntersectionObserver on each row uses the workflow scroll
container with a 320 px vertical margin. Labels and actions remain mounted
to preserve row heights. A focused button stays mounted across scrolling.
Mask ownership, selection counts and edits still use the full alignment.

Headless Chrome, production React, 958 px horizontal viewport. Against
`8bc757b`, three mounts per implementation in alternating order on the
same 10 × 600 grid (old/new/new/old/old/new):

| Median | Memoized | Windowed |
|---|---:|---:|
| Initial residue buttons | 6,000 | 640 |
| Mount and synchronous layout | 589.4 ms | 72.2 ms |
| Replace full mask | 226.4 ms | 25.0 ms |
| Incremental preview | 6.9 ms | 3.7 ms |

The harness checked absolute columns on a drag from 3 to 301, focus after
scrolling and Tab, the last column, resize and 16 × 22 px button geometry.
On a 100 × 600 grid in a 360 px high container, eight rows had mounted
residues at each end of the scroll range; total height stayed 9,006 px.
These synthetic checks exclude paint, persistence and live Mol* updates.
Local harness: `tmp/performance-homology/window.cjs`.

## Next work

Profile actual drag, hover and keyboard navigation in a full workspace.
Check bilateral picks, focus, tooltips,
mask overlaps, gap edits and drag across row boundaries. For long chains
and all-pairs grouping, measure main-thread stalls
and consider a worker with cancellation and stale-result checks.
