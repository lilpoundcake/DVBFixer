# Cluster distance construction

`compute_distance_matrix` evaluates the strict upper triangle in tiles of
up to 64 × 64 frame pairs for float64 radians with 1–7 torsions. Making
frames contiguous lets NumPy reduce across many pairs at once. The sine
and difference buffers are reused; the float32 output still costs 4N²
bytes. Temporary storage can increase on short trajectories. Other
precisions and wider reductions retain the row loop to preserve rounding.
An exploratory 24-torsion tiled run showed no clear speedup.

Each pair keeps its original subtraction direction and
`atan2(sin(delta), cos(delta))` calculation, including roundoff at full
turns. A modulo shortcut could change membership at an inclusive cutoff.
`tests/test_cluster_distances.py` compares finite matrix bytes against the
old loop, checks NaN positions and zero diagonals, and compares GROMOS
results around 30° using adjacent float32 values, at zero and at 180°.

## Local controls

Apple M3 Pro, macOS arm64, Python 3.12.13, NumPy 2.4.6. Compared the
function from `cceae94` and the working tree in one process. Each case
had an exact output check and warmup, then 12 alternating pairs. Timings
are wall milliseconds (median and interquartile range). Peaks are
separate `tracemalloc` runs in KiB excluding inputs. Local harness and
raw measurements: `tmp/perf3-distance/{bench.py,final.txt}`.

Use the [WP6](performance-wp6.md) consecutive `default_rng(42)` draws:
1,200 × 6 uniform (−180°, 180°), normal (0°, 30°) and normal (0°, 3°).
The linkage control selects mixed columns `[0, 1]`; the small control
takes its first 100 frames. Wide uses the next normal (0°, 30°) draw
of shape 600 × 24. Combined includes default GROMOS on the mixed matrix.
These synthetic controls exclude trajectory loading, exports and plotting.

| Control | Before ms | After ms | Peak KiB before → after |
|---|---:|---:|---:|
| Uniform | 218.67 (206.39–232.27) | 193.74 (178.05–202.61) | 5972 → 6163 |
| Mixed | 153.69 (143.96–164.45) | 127.95 (126.10–134.69) | 5972 → 6163 |
| Dense | 73.24 (70.90–76.49) | 62.63 (61.08–64.52) | 5972 → 6163 |
| Linkage | 49.06 (47.97–51.10) | 43.07 (42.15–46.12) | 5748 → 5902 |
| Wide (unchanged loop) | 136.80 (134.64–140.82) | 135.35 (132.29–139.54) | 2085 → 2085 |
| Small | 1.42 (1.37–1.47) | 0.84 (0.80–0.94) | 68 → 360 |
| Combined | 144.01 (137.05–151.75) | 120.69 (112.33–126.41) | 7104 → 7104 |

Mixed construction took 17% less median time; combined took 16% less.
Compare within each row: the separate combined run had a faster baseline
than the standalone run. All distance matrices matched byte for byte and
combined IDs, centers and populations matched exactly on this host.
