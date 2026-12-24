# Mol* GUI: chain extraction during loading

`MolstarViewer` extracts chains on hierarchy selection notifications for both
viewers. The primary also extracts elements and metadata. `extractChains` used
linear searches for each new observed residue and each matching sequence
position. A per-call map keyed by case-sensitive chain and numeric `label_seq_id`
now serves both passes. The first observation wins across units. Consuming
matches leaves the extra observed residues in encounter order; the original
array remains available if sequence access throws. Final sorting is unchanged.
The temporary index uses space proportional to observed residues.

## Headless measurements (milliseconds)

macOS, Node 24.9.0, Mol* 5.8.0, baseline `4f45104`. Each input is under
`tests/fixtures/`. Read the PDB into memory, run `parsePDB`, `trajectoryFromPDB`
and `Structure.ofModel` on the representative model, and expose that structure
as the first plugin hierarchy entry. Compare both helpers in one esbuild Node
bundle using `assert.deepStrictEqual` on their complete results. All three
matched. After ten warmups, take the median of 51 calls per helper, reversing
the four helpers' execution order each round. The loci query selects the first
present residue in each of the first two chains with multiple residues.

| Input | Atoms | Chains before | Chains after | Elements | Pair loci | Parse + model¹ | Contacts¹ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `overlap/8dis_t_u.pdb` | 7,722 | 1.370 | 0.369 | 0.930 | 0.141 | 46 | 145 |
| `assemblies/8XJ0.pdb` | 12,286 | 1.787 | 0.621 | 1.669 | 0.080 | 60 | 87 |
| `insertion_codes/7K8S.pdb` | 29,649 | 6.742 | 1.655 | 3.986 | 0.232 | 154 | 199 |

¹ Single timings for context. Contacts measure Mol* `computeInteractions` with
default parameters and synchronous runtime, excluding the panel's bond scans
and row construction. Interaction clicks invoke selection and focus separately,
each compiling a MolScript query. Pair queries were inexpensive here. Selection,
contact calculation and rendering remain unchanged. The 2.9–4.1× improvement
applies only to chain extraction. These measurements exclude browser rendering,
presets, camera updates and file I/O.

Focused regression: `cd gui` and run `npm test -- src/lib/molstar-helpers.test.ts`.
The tests use real parsed units with a controlled sequence table to exercise
repeated units, case-sensitive chains, observed component precedence, missing
and extra residues, ordering and fallback after a partial sequence read.
