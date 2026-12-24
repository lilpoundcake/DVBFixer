# WP5: shared sequence placement and diagnose startup

Measured 2026-12-24 on macOS arm64, CPython 3.12.13, with
`PYTHONPATH=src ~/micromamba/envs/dvbfixer/bin/python`. Baseline: `187f78c`.
Local scripts, profiles and reports are under `tmp/performance-wp5/`.

## Exact placement

For observed length Q and reference length R, observed residue i can only
occupy i+k with 0 ≤ k ≤ R−Q: each observed residue consumes one reference
position, and skipped positions can never be recovered. The recurrence
therefore visits Q(R−Q+1) cells. It rolls match scores and ambiguity flags
in place, carries one affine gap state, and stores two traceback flags in
one byte per cell. A tie between distinct transitions implies at least two
paths; only that distinction was observable in the previous capped counts.
Traceback prefers the earliest end, match over gap, and opening over extending
on equality. The original integer ranking still places sequence score first,
then peptide continuity, then author numbering.

A literal match reaches the upper bound when the query lacks X, a match
beats both zero and a mismatch, opening costs points and extending cannot
gain points. Only other contiguous exact matches can tie. Searching again
one position after the first start catches overlapping repeats. Evidence
cannot distinguish these placements because none splits a peptide.

Median milliseconds per workload over five warm in-process `timeit` repeats.
Peak bytes are separate `tracemalloc` runs, including result construction;
they measure Python allocations, not process RSS. The two fastest new cases
used 100 calls per repeat. Other repeats used one workload each.

| Alignment workload | Before ms | After ms | Before peak bytes | After peak bytes |
|---|---:|---:|---:|---:|
| 5J13 renumber, six calls | 284.13 | 12.61 | 6,797,506 | 45,350 |
| A×499 + B vs A×500 | 193.71 | 0.244 | 27,167,070 | 55,070 |
| A×500 vs A×520 | 198.42 | 0.013 | 28,121,526 | 17,342 |
| AB repeated 125 times vs CA repeated 250 times | 93.43 | 14.25 | 14,711,764 | 99,964 |

The 5J13 workload replays the outer alignment calls captured during
`renumber tests/fixtures/protein_context/5j13_selected.pdb` with original
evidence: 109/147, 213/245 and 209/263, each twice. Parsing and file I/O
are excluded. The 22.5× result applies to these calls alone. A wide length
difference still permits quadratic work and traceback storage. Ambiguous
inputs with evidence can still require two passes.

All result fields matched the baseline on the measured cases and 30,000
seeded comparisons (Python `Random(741)`, alphabet `AXbs`, lengths 1–12
plus 0–10 reference residues, alternating default and random integer scores
from −5 to 5, two thirds with mixed peptide and insertion-code evidence).
The new frozen examples pin wildcard and custom-score behavior as well as
the chosen path. Focused pytest: **75 passed** across `test_sequence_alignment`,
`test_sequence_evidence`, `test_diagnose_steric`, `test_diagnose_steric_exclusions`
and `test_diffusion_cli.py::test_frozen_request_uses_exact_request_and_source_root`.
Coverage includes locked PIR placement, 8B01, the 5J13 Cys–Ser boundary,
exhaustive small-case ranking and frozen request reuse. Ruff passed on the
three changed Python files.

## Diagnose and startup

`-X importtime` showed eager XML and resource dependencies through steric
presets. Moving those imports into the cached OpenMM bond-template reader
leaves both modules unloaded on a plain diagnose import here. Alternating
fresh subprocesses calling `dvbfixer.cli.main()` with `diagnose --help`
on matched source copies gave medians **83.79 → 75.12 ms** (ten measured
pairs after two warmup pairs). All stdout and stderr bytes matched, including
an existing diagnostic summary triggered by help text. Absolute startup is
load-sensitive: a separate earlier five-run baseline gave 31.33 ms for
top-level help and 62.41 ms for diagnose help. Actual steric runs still pay
for loading templates.

Default diagnose on the 7,917-atom 5J13 fixture took a baseline median
3.90 s across five fresh processes after warmup, with Python sterics and
Probe absent. Exit 1 reflects findings. The text report matched byte for
byte after the import change. In one cProfile run, misplaced-H detection
took 3.25 of 5.51 s; 3,709 calls each to `_bonded_heavy_parent` and
`_hydrogens_bonded_to` spent 2.59 s combined in self time scanning bonds.
The [WP3 follow-up](performance.md#wp3-preparation-and-openmm) indexed
these bonds and measured the full diagnostic command separately. The
help-text summary in the shared CLI capture layer remains to investigate.
No parser or frozen schema changed in WP5.
