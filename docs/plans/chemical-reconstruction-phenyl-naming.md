# Prospective naming of generated phenyl ring sides

Select one geometry using the existing expanded distal-axis axial pool and
overlap+χ ranking. Then, on the raw selected pose only, keep names when
CA–CB–CG–CD1 lies in [−90°,90°). Otherwise jointly swap CD1/CD2 and CE1/CE2
only when CA–CB–CG–CD2 is in that interval. Keep and flag original names
if neither is in range. No angular tolerance, no refitting, no reference in
selection or naming. Restrict to PHE/TYR with all four atoms generated.
Recheck raw and rounded named geometry; a failed check has no named score.
Freeze all labels, decisions and resulting coordinates before measuring
exact-name fixed-frame rounded RMSD against **unchanged** deposited names.

All first interior PHE/TYR sites in the first chain of ten new full RCSB PDB
entries were screened before generating coordinates. Ten of twenty passed:
1ROP PHE14/TYR49, 2RN2 PHE8/TYR22, 1RIS PHE60/TYR4, 1RBP PHE9/TYR25 and
1UBI PHE4/TYR59. 1FKB/1CYO/1PLC had altlocs; 1YCC/1HRC had unresolved
connection chemistry. Keep all exclusions and empty pools; no replacements.
1UBI is a separate ubiquitin structure, not an independent fold relative to
previous 1UBQ studies. The preflight ledger is pinned in the private runner.
