# Synthetic ring placement: clear 14/16, blocked 0/16

The [protocol](chemical-reconstruction-placement-synthetic-v1.md) was frozen in
`c17e367`; implementation `1a58cae` ran both cases once, with two independently
verified regular-six FT1 bodies and eight starts per body. The 16 pairs of
starting structures were identical between cases. Only the opaque fixed atom's
position differed. These are dependent starts on two toy geometries.

| Case | SLSQP calls | Solver status 0 | All raw and rounded audits pass |
|---|---:|---:|---:|
| Clear attachment | 16 | 14 | 14 |
| Opaque atom at anchor midpoint | 16 | 0 | 0 |

Two clear starts (intrinsic +, placement −, quarter turns 1 and 3) ended with
SLSQP status 4. Both retained bond and angle violations in both phases, even
though their minimum separations exceeded 0.7 Å. The other clear starts
demonstrate feasibility, so status 4 is not an infeasibility certificate.
Blocked returns: eight status 4, seven status 8, one status 9. All sixteen
violate at least one bond bound in both phases. The independent midpoint
certificate limits obstacle clearance to 0.654 Å **if** both anchor bonds
satisfy their upper bounds; a returned geometry may avoid the obstacle by
violating a bond. Neither outcome is accepted. No retries or selection.

Run root `tmp/chemical-reconstruction-cycle-solver-v1/placement-synthetic-v1-01/`;
manifest SHA-256 `8fdde83d6a829a7b0f45564d90b13042541c89a9159b5fe42fedac725d9613a2`.
Each label retains fixed atoms, starting pose, returned variables, callback
counts, raw/rounded coordinates and findings. Read-only verification checked
all member hashes, all fixed coordinates, rigid transforms, source-frame cube,
rounding and all 9 bonds, 11 angles and 30 eligible separations on both phases
without another optimizer call.

This tests rigid pose and one flexible linker in a fixed geometric environment.
It does not implement chemical source admission, arbitrary linker subgraphs,
global protein chirality or native accuracy measurement. No PDB was processed.
