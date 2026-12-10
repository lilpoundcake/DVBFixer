# VAL/THR distal-branch repair in full files: ref2015 versus PDBFixer

**Raw-deposition stress test.** These denominators mix background preparation
with repair of the two deliberately deleted atoms. For a matched repair
benchmark use the [qualified-parent repeat](prepared-branch-grid.md).

55 masks in eight depositions; 18 previously evaluated sites, 37 new to the
public-grid comparison. Not 55 independent proteins or a random PDB sample.
Select the first four eligible internal VAL and THR per deposition (when
present). Remove both distal atoms, retaining CB, all other observations and
water. One file per mask. Sources, reference and masked digests, frozen site
list, PDB/dat pairs, raw energies, commands and failure logs are retained in
`tmp/public-grid-ref2015-01/`. See [paired results](public-grid-ref2015.csv).

All arms use `prepare`. Legacy uses its normal PDBFixer preparation. Compare
the current experimental backend against the fixed-CB axis grid with its
original selector and the same grid scored by PyRosetta 2026.06 `ref2015`.
Fresh import per rounded candidate, fixed seed 7, explicit waters, no packing,
H optimization or minimization by Rosetta. Check physical heavy coordinates,
inter-residue and target bonds, consistent residue types, and unchanged heavy
coordinates after scoring. Permit Rosetta-owned missing terminal OXT. This is
heavy-input scoring with scorer-built H, not scoring the final PROPKA-derived
hydrogenated PDB. Use only independently feasible grid candidates; lowest
total energy wins, ties prefer the original choice. Hidden tips are used only
after selection. Ordinary downstream geometry rescue remains active: on two
replay sites it moved the selected tips by up to 0.47 Å. Report final RMSD.

| New masks (37) | PDB/dat | OpenMM readback | Also local geometry + target ownership and exact dat |
|---|---:|---:|---:|
| Current | 29 | 29 | 23 |
| Fixed CB, original selector | 29 | 29 | 27 |
| Fixed CB, ref2015 route | 26 | 26 | 25 |
| Legacy / PDBFixer | 37 | 37 | 10 |

One new and one replay site on the ref2015 route used the unchanged fallback,
not the scorer. Three 1ROP scorer imports created non-target heavy atoms and
were refused; all eight 1FNA masks were refused by both chemical grid routes.
Readback uses ff19SB/TIP3P. Record preservation is a separate column; a
rewritten legacy ATOM record is not by itself evidence of coordinate movement.

On 22 new mutual current/axis passes, median exact-name RMSD fell from 2.439
to 0.219 Å (11 better, one worse, ten unchanged). On 24 new mutual passes
actually scored by ref2015, axis/ref2015 medians were 0.219/0.259 Å; all five
switches worsened, and errors above 1 Å increased from six to ten. Both
switched VAL cases remained worse with symmetric naming. On ten new mutual
axis/legacy passes, five wins each, medians 0.286/0.361 Å. On all 17 mutual
passes, legacy won ten, axis seven. Do not rank methods by comparing medians
on their respective survivors.

To reproduce with the retained sources: set `REF_PY` to the authorized local
PyRosetta interpreter, run `python -m scripts.probe_ref2015_public_grid run NEW_DIR`
from the scientific environment (repository and `src` on `PYTHONPATH`, its
executables on `PATH`, OpenMM/OMP/OpenBLAS threads set to one), then
`python -m scripts.summarize_public_grid_ref2015 NEW_DIR NEW_REPORT.csv`.
The original current controls were executed separately on the same frozen
inputs (`current.csv`); the runner now includes them directly. No production
dependency, trained data, default change or packer qualification.
