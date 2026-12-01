# Private aromatic ranking and separate TYR initializer control

Freeze before scoring. Baseline `f1ee197`. On the eight comparison-01 masks,
use only previously accepted raw poses and the original source observations.
Keep the separately verified 2CI2 TRP record labelled retrospective; keep both
empty pools. Never repeat or modify a historical proposal. Compare raw frozen
least-squares selection with the minimum of the following dimensionless heuristic:

* full existing `score_sterics` sum of squared VDW overlaps divided by 1 Å²;
* plus `(1 + cos(3 chi1))/2` for N–CA–CB–CG (staggered preferred);
* plus `cos(chi2)^2` for CA–CB–CG–CD1 (edge-on preferred, 180° periodic).

Equal weights; no table, learned term, weight sweep, objective tolerance or
native-dependent tie break. Ties use original objective, movement and label.
Score both selectors by exact-name fixed-frame rounded RMSD after locking
choices. Compare only matched cells; report failures and singleton pools.

Prospective validation: first interior PHE, TYR, TRP in chain A of hen
lysozyme `tests/fixtures/protein_context/scoring_followup/1AKI.pdb`, SHA-256
`c75d7a689617248cdd92dc6633531d2506fb9bef1e6e21e26c8f579ae6955abb`:
PHE3, TYR20, TRP28. Use unchanged whole-sidechain masks, intrinsic/placement
runner, readback and all labels once. No substitute if admission, construction
or readback fails. Both selectors share the same fixed accepted pool.

Separately, on the two historical TYR nonselections only, test **initial
geometry**, not convergence or native accuracy: solve the two observed
N–CA–CB and C–CA–CB angular constraints for the Cβ unit vector and select
its sign from declared stereo. Place CG with declared CA–CB–CG and CB–CG
metrics, at chi1 labels −60°, +60°, 180°, 0°; orient each accepted intrinsic
ring by its CG outward bisector toward CB, at two opposite plane orientations
per chi1. Place OH on CZ's outward bisector at its scalar target distance.
Measure both raw and rounded source geometry, including all context, shape,
cube and global-L; preserve conflicts and compare against the original eight
starts. No minimization or native scoring in this separate seed experiment.
