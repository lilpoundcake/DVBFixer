# Long sidechain reconstruction, 2026-12-21

Private experiments on `5fe4b95`, version 0.10.2. The public comparison is
shared `prepare --heavy-backend chemical-reconstruction` versus seeded
`prepare --backend legacy`, keeping water and standard atom names. Both use
the usual H workflow. This measures the complete command, including any
differences in H placement. No gap modeling or reference-based selection.

## New deposits

The [parent ledger](long-parents-2026-12-21.csv) lists the 12 RCSB PDB
downloads and their SHA-256 digests. The observed-residue protocol removes
H/D and SEQRES/MASTER from working copies. Whole-parent qualification includes
the standalone chemical route, legacy and shared-heavy; eight refusals were
at standalone stages, one at shared-heavy. These are protocol exclusions,
not nine measured failures of shared-heavy on masks. The three accepted parents
(1MJC, 1SHF, 1WHI) required no background completion. No family split was
enforced. Do not treat masks within a parent as independent proteins.

`scripts/probe_long_rotamer_transfer.py --prepare-only` selected the first
eligible internal site per ARG, GLU, GLN, LYS and MET per parent in file
order. Only the named atoms beyond observed CB were removed. Both commands
received the same damaged bytes. The [paired readback](long-pairs-2026-12-21.csv)
records local findings, assembly, target bonds and state, stereochemistry,
observation preservation, `.dat` ownership, and symmetry-aware heavy RMSD in Å.
Recalculate with `python scripts/summarize_long_pairs.py docs/research/long-pairs-2026-12-21.csv`.

| Metric | Shared | Legacy |
|---|---:|---:|
| Published and intact on readback | 13/13 | 13/13 |
| Also passed local audit | 13/13 | 2/13 |
| Passed and within 1 Å | 1/13 | 0/13 |
| Over 2 Å on intact pairs | 9/13 | 8/13 |
| Median RMSD on intact pairs | 2.500 | 2.650 |

Shared was closer on 5/13 pairs. The median of paired differences (shared
minus legacy) was **+0.277 Å**, despite the lower marginal median. Legacy
was closer on both mutual local passes: 1SHF ARG96 and 1WHI MET112. The
largest of these regressions was ARG96 (5.987 vs 2.181 Å). This does not
establish noninferiority. The local geometry audit shares chemical norms
with the reconstruction algorithm.

The [heavy-only grids](long-grid-2026-12-21.csv) from
`scripts/probe_long_rotamer_availability.py` contained a feasible ≤1 Å
candidate on 10/13 coarse and 12/13 expanded masks (±30° single-axis
offsets). The experimental 12–6 score selected one on 2/13 and 0/13,
respectively. These minima are retrospective and lack full H readback.
On 1SHF ARG96 the expanded grid reached 0.957 Å but packing chose 6.628 Å.

## Repeats and external contacts

[Five fresh prepare runs per arm and site](long-repeats-2026-12-21.csv)
reused the three mutual passes from the earlier 36-mask panel: 1SRL ARG19,
GLU30 and 2LYZ ARG14. All 30 passed; within each site and arm the sorted
heavy identity/coordinate digest was constant. Legacy remained closer on
each site. These repeats test stability on three selected sites only.

[External Probe counts](probe-contacts-2026-12-21.csv) and
[summary](probe-summary-2026-12-21.csv) cover the original 36 pairs from
1PHT, 1SRL and 2LYZ. Probe 2.18.211005 ran 144 times on saved outputs with
explicit H, waters excluded, variant names mapped to parent labels, condensed
self ALL, `-mc -het -nowaters`. Count each unordered `bo`/`so` pair once
per structure at ≥0.40 Å overlap, excluding pairs with any `hb` label.
Local means touching a restored heavy atom or an H assigned to one by nearest
same-residue heavy atom within 1.35 Å. Fourteen unassigned H outside target
residues stayed in background. Nuclear radii were primary.

| Severe pairs summed across masks | Shared | Legacy |
|---|---:|---:|
| Direct restored heavy | 98 | 144 |
| Attached H only | 112 | 124 |
| Local combined | 210 | 268 |
| Whole structures excluding water | 2338 | 2314 |

Shared had fewer local pairs on 13 masks, equal on 12 and more on 11.
Both had local clashes on 23/36 masks. Electron radii gave 245 vs 299
local pairs. The local reduction does not extend to global counts. These
are pair counts, not normalized clashscores. Raw files and protocol:
`tmp/probe-dec21-01/`; repeated preparations: `tmp/repeats-dec21-01/`.

## Known failures and selection

The private `--geometry-only` retry on [three saved failures](geometry-regressions-2026-12-21.csv)
recovered all three local passes with identical `.dat` files. 1AKI MET12
replayed an earlier result (0.274 Å); 2LYZ MET12 changed from 0.568 to
1.331 Å, ARG61 from 5.608 to 4.219 Å (legacy 1.093 Å). The latter two
retain an unrelated short H contact at A122 HB3–A125 NH1. These are selected
failures, not a population success rate.

On 1SRL ARG19, [the frozen rule](arg-cluster-a19-2026-12-21.md) used all
1,995 poses. The [nine-slot comparison](arg-cluster-a19-2026-12-21.csv)
improved the best available error from 2.215 to 1.486 Å but worsened the
OBC2 winner from 2.215 to 3.423 Å. All 17 unique shortlisted poses passed
readback. Both omitted sub-Å poses belonged to the same cluster and lost
to both winners when rescored retrospectively. The two retrospective rows
do not enter either selection. Retained work: `tmp/arg-cluster-dec21-01/`,
`tmp/regression-dec21-01/`, `tmp/paired-dec21-01/`.
