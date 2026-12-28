# `dvbfixer parametrize`

[User guide](../README.md) · [Command index](index.md) · [CLI reference](../reference/parametrize.md)

Parametrizes an eligible isolated small molecule with **GAFF2** force field (single
point of compatibility with AMBER protein force fields) and writes a
GROMACS ligand files: `<name>.itp`, `<name>.gro`,
`posre_<name>.itp`. Designed for the parts of a system that don't have
RTP/template coverage in `dvbfixer top` — buffer components, drug molecules,
co-factors, organic ligands.

## Quick start

Given an isolated acetate molecule with net charge −1:

```bash
dvbfixer parametrize acetate.pdb -n ACET --net-charge -1
```

**Result:** `ACET.itp`, `ACET.gro`, and `posre_ACET.itp` in the output directory.
Requires AmberTools. Supply the actual net charge of your molecule; do not copy
the example charge to unrelated inputs. This is not a generic cofactor or
metal-coordination workflow.

## Pipeline

```text
input (.pdb/.mol2/.sdf)
    └─→ antechamber  (GAFF2 atom types + charges)
            └─→ parmchk2  (fill in any missing bonded params)
                    └─→ tleap  (AMBER prmtop + inpcrd)
                            └─→ ParmEd  (AMBER → GROMACS .top + .gro)
                                    └─→ dvbfixer  (split into .itp + posre.itp)
```

All AmberTools binaries ship with the bundled environment (`antechamber`,
`parmchk2`, `tleap`); no separate install needed.

## Charge methods

| Method | Flag | Requirements |
|--------|------|--------------|
| AM1-BCC | `-c bcc` (default) | AmberTools in the main environment |
| RESP via PySCF | `-c resp --qm-engine pyscf` | Included in Standard and Desktop; uses input geometry |
| RESP via Gaussian | `-c resp --qm-engine gaussian` | Licensed external Gaussian run |
| RESP via PSI4 | `-c resp --qm-engine psi4` | Separate pinned PSI4/psiresp environment |

Use the charge method required by your protocol. For RESP, choose one of
the three engines explicitly. Old scripts that pass `-c resp --gen-gaussian` or
`-c resp --gaussian-log` auto-promote to `--qm-engine gaussian` (with an
INFO line) for backwards compatibility.

## Quick start (AM1-BCC)

One command, ~10 seconds:

```bash
# Neutral molecule
dvbfixer parametrize molecule.pdb -n MOL -v

# Charged: e.g. acetate (charge -1)
dvbfixer parametrize acetate.pdb -n ACET --net-charge -1 -v

# Open-shell radical: e.g. NO* (multiplicity 2)
dvbfixer parametrize radical.pdb -n RAD --net-charge 0 --multiplicity 2 -v
```

Acetate output (in current directory):
- `ACET.itp` — includes `[ defaults ]`; see [integration](#integration-with-dvbfixer-top) before combining
- `ACET.gro` — coordinates with FF atom names
- `posre_ACET.itp` — position restraints (`#ifdef POSRES`)

## RESP via PySCF (free, recommended)

PySCF is a Python QM package with clean pip wheels for macOS arm64 +
Linux x86_64. No native-library conflicts with OpenMM. dvbfixer
implements the AMBER-standard 2-stage RESP-A1 fit directly in numpy
on top of PySCF's HF/6-31G* wavefunctions.

```bash
dvbfixer parametrize acetate.pdb -n ACET --net-charge -1 \
    -c resp --qm-engine pyscf -v
```

What happens internally:
1. antechamber runs in `bcc` mode to assign GAFF2 atom types.
2. PySCF builds the molecule (`gto.Mole`), runs HF/6-31G* SCF (no
   geometry optimisation — uses input coords; pre-optimise via
   `dvbfixer minimize` if needed).
3. dvbfixer generates a Merz-Kollman ESP grid (4 Connolly shells at
   1.4-2.0× vdW radii, ~1 point/Å² density).
4. ESP at each grid point is evaluated via `mol.intor('int1e_grids')`
   contracted with the SCF density matrix + analytic nuclear sum.
5. Stage 1 RESP fit: linear least-squares with `Σq = Q_total` +
   H-equivalence constraints (H atoms bonded to the same heavy atom
   share a charge — handles methyl/methylene/amine symmetry).
6. Stage 2 RESP fit: same + hyperbolic restraint `a·(√(q² + b²) - b)`
   on heavy atoms (AMBER defaults a=0.001 Hartree, b=0.1 e), iterated
   to self-consistency.
7. mol2 charges from step 1 are overwritten with the RESP-A1 values.

Verified on acetate (`test/acetic_acid/acetate.pdb`):
- Net charge -0.999998 (target -1, error < 1e-3)
- Methyl-H charges identically +0.040 (H symmetry enforced)
- Per-atom charges within ~0.01 e of published RESP-A1 reference values

Tuning knobs (shared with the PSI4 backend):
- `--qm-method 'HF/6-31G*'` — QM method/basis. AMBER RESP-A1 standard;
  override only if you know why.
- `--qm-nthreads 4` — OpenMP threads (applies to PSI4; PySCF reads
  `OMP_NUM_THREADS` env var if you need to tune its parallelism).
- `--qm-memory '4GB'` — memory cap (applies to PSI4; PySCF reads
  `PYSCF_MAX_MEMORY` env var if you need to tune).

## RESP via PSI4 (separate environment)

Use the pinned environment from the repository root or the separate
`--runtime psi4` installer described in [installation](../installation.md).
The verified combination uses PSI4 1.9.1, psiresp 0.4.2, Pydantic <2 and
Libint 2.9.0. Keep dvbfixer in its main environment.

```bash
micromamba create -n psi4 -f environments/psi4.yml

# From the main dvbfixer environment:
dvbfixer parametrize acetate.pdb -n ACET --net-charge -1 \
    -c resp --qm-engine psi4 --psi4-env psi4 -v
```

`--psi4-env` accepts a name or environment prefix. For an installer runtime,
pass its `environment` subdirectory. A conda-family runner must be on `PATH`.
If preflight fails, check the selected environment and both imports.

PSI4 optimizes geometry at the requested level (default HF/6-31G*). The
worker retains the input bond graph in QCSchema and uses QCEngine's
`AtomicResult` to construct the wavefunction. It computes the grid and ESP
on the orientation owned by `psiresp.configs.TwoStageRESP`, then calls
`compute_charges()`. The fitted charges replace the initial typing-pass
charges before `parmchk2`, `tleap` and ParmEd.

## RESP via Gaussian (commercial, three-step)

Use this path if you already have a Gaussian licence. Otherwise prefer
the included `--qm-engine pyscf` route.

### Step 1 — generate the Gaussian input

```bash
dvbfixer parametrize molecule.pdb -n MOL --net-charge -1 \
    -c resp --qm-engine gaussian --gen-gaussian
```

Writes `molecule.com`. The file is a complete Gaussian input with:

```text
%mem=4GB
%nproc=4
%chk=molecule.chk
--Link1--
#HF/6-31G* SCF=tight Test Pop=MK iop(6/33=2) iop(6/42=6) opt
# iop(6/50=1)

RESP charges for molecule (q=-1, m=1) — YYYY-MM-DD

-1   1
    C   ...
    ...

molecule.gesp
```

This is the AMBER-standard RESP recipe: **HF/6-31G\*** with Merz-Kollman
ESP grid (`Pop=MK`, `iop(6/33=2)` writes ESP to log, `iop(6/42=6)`
sets grid density). Geometry is optimised first (`opt`) so charges
reflect the equilibrium structure. The trailing `molecule.gesp` writes
the ESP grid to a separate file consumed by antechamber later.

Resource controls:
- `--gaussian-mem 8GB` — for larger molecules (>50 atoms)
- `--gaussian-nproc 8` — parallel cores
- `--gaussian-method 'B3LYP/6-31G*'` — non-default method (rarely needed;
  changes the resulting charges)

### Step 2 — run Gaussian

On your QM-capable machine:

```bash
g16 < molecule.com > molecule.log
# or
g09 < molecule.com > molecule.log
```

Both `g09` and `g16` produce the same antechamber-compatible output.
Runtime depends on molecule size: a 20-atom organic typically finishes
in 10-30 minutes on 4 cores.

Verify success:
```bash
tail molecule.log    # should end with "Normal termination of Gaussian"
ls molecule.gesp     # ESP grid file should exist
```

### Step 3 — finish parametrization

Pass the `.log` back to dvbfixer:

```bash
dvbfixer parametrize molecule.pdb -n MOL --net-charge -1 \
    -c resp --qm-engine gaussian --gaussian-log molecule.log
```

Antechamber extracts the ESP from the log, fits RESP charges, and
emits the same `.itp` / `.gro` / `posre_*.itp` triplet as the AM1-BCC
path.

## Options

Listed in priority order — input & basic chemistry first, then the
RESP backend selector, then per-backend tuning knobs.

### Input / output

| Flag | Default | Description |
|------|---------|-------------|
| `input` | (required) | Input structure: `.pdb`, `.mol2`, `.sdf`, or `.mol` |
| `-o`, `--output` | input stem | Prefix for Gaussian `.com` and retained intermediates; its parent selects the destination for final files. |
| `-n`, `--name` | input stem (uppercased) | Name for `[ moleculetype ]` and final `.itp`, `.gro`, and `posre_*.itp` filenames |

### Chemistry

| Flag | Default | Description |
|------|---------|-------------|
| `-c`, `--charge-method` | `bcc` | `bcc` (AM1-BCC) or `resp` (choose a QM engine) |
| `--net-charge` | `0` | Net molecular charge (integer) |
| `--multiplicity` | `1` | Spin multiplicity (1 = singlet, 2 = doublet, …) |

### RESP backend (only when `-c resp`)

| Flag | Default | Description |
|------|---------|-------------|
| `--qm-engine` | (required for `-c resp`) | `pyscf` (included), `gaussian` (commercial license), or `psi4` (separate conda environment) |

### QM compute knobs (shared by `pyscf` and `psi4` backends)

| Flag | Default | Description |
|------|---------|-------------|
| `--qm-method` | `HF/6-31G*` | QM method/basis. AMBER RESP-A1 standard. |
| `--qm-nthreads` | `4` | OpenMP threads (PSI4 only; PySCF reads `OMP_NUM_THREADS`) |
| `--qm-memory` | `4GB` | Memory cap (PSI4 only; PySCF reads `PYSCF_MAX_MEMORY`) |
| `--psi4-env` | `psi4` | Name or prefix of the separate PSI4/psiresp environment |

### Gaussian-specific (only when `--qm-engine gaussian`)

| Flag | Default | Description |
|------|---------|-------------|
| `--gen-gaussian` | off | Generate `.com` and exit (implies `--qm-engine gaussian`) |
| `--gaussian-log` | none | Consume Gaussian `.log` (implies `--qm-engine gaussian`) |
| `--gaussian-method` | `HF/6-31G*` | Method written into the `.com` |
| `--gaussian-mem` | `4GB` | `%mem=` directive in the `.com` |
| `--gaussian-nproc` | `4` | `%nproc=` directive in the `.com` |

### Housekeeping

| Flag | Default | Description |
|------|---------|-------------|
| `--keep-intermediate` | off | Keep `mol.mol2`, `mol.frcmod`, `mol.prmtop`, `leap.log` |
| `-v`, `--verbose` | off | Show every antechamber/tleap/parmchk2 invocation |

## Input format notes

- **PDB** — atoms inferred from records; element from column 76-78 (or atom name).
  Hydrogens must already be present (run `dvbfixer prepare` first if needed).
- **MOL2** — preferred for mixed valence and complex aromatic systems
  (bond orders are explicit).
- **SDF** — supports stereo perception and is the easiest to round-trip
  from RDKit / OpenBabel.

For PDBs without proper coordinates (e.g. straight from a SMILES + Open
Babel `--gen3d` invocation), `obminimize -ff UFF` cleanup before
parametrize improves antechamber atom-typing reliability:

```bash
obabel input.pdb -O cleaned.pdb --minimize --ff UFF
dvbfixer parametrize cleaned.pdb -n MOL
```

## Output files

For `-n MOL` and the default AM1-BCC flow, three files in the output
directory:

| File | Purpose |
|------|---------|
| `MOL.itp` | `[ defaults ]` + `[ atomtypes ]` + `[ moleculetype ]` |
| `MOL.gro` | Coordinates with FF atom names |
| `posre_MOL.itp` | Position restraints for `#ifdef POSRES` blocks |

For example, `-n MOL -o gmx/trial --keep-intermediate` writes those three
files under `gmx/` plus intermediates such as `gmx/trial_mol.mol2`.
Create `gmx/` first. The Gaussian generation step would write `gmx/trial.com`.
Without `-o`, final files go to the current directory. Conversion stages
name-based files there before moving them, so use a clean working directory
and distinct molecule names to avoid overwriting an earlier run.

## Integration with `dvbfixer top`

For an isolated, noncovalently bound ligand and a compatible AMBER protein,
start from separate inputs in the intended complex coordinate frame:

```bash
mkdir -p gmx
dvbfixer parametrize acetate.pdb -n ACET --net-charge -1 -o gmx/acetate
dvbfixer top protein.pdb --ff amber --water opc -o gmx/topol.top
```

These commands produce separate files. **Do not include `ACET.itp` unchanged:**
it and `ffparams.itp` both contain `[ defaults ]`. Assemble a working copy:

1. Compare nonbonded functions, combination rules, pair generation and 1–4
   scaling. Stop if incompatible. Keep exactly one `[ defaults ]` section
   at the start of the topology, supplied by `ffparams.itp`.
2. Collect ligand `[ atomtypes ]` in `ligand_types.itp`, resolving duplicate
   names and checking parameters across all components. Include it after
   `ffparams.itp` and before **any** `[ moleculetype ]`. Keep each ligand's
   `[ moleculetype ]` and subsequent interaction and POSRES sections together
   in a separate file, e.g. `ACET_molecule.itp`, with `posre_ACET.itp` available.
3. Include the molecule files before `[ system ]`. Add `ACET 1` for one copy
   under `[ molecules ]`. Retain the actual generated protein names and counts.
4. Assemble matching coordinates from `conf.pdb` and `ACET.gro` in that same
   molecule and atom order, accounting for Å versus nm. Verify the ligand pose,
   atom counts, charge and restraints. Preprocess with `gmx grompp` using
   appropriate simulation inputs and investigate all warnings before MD.

This example does not validate GAFF2 mixing with CHARMM, Amber19SB's restricted
route, ACPYPE mixed scaling, or a covalently attached component.

## Common gotchas

- **Net charge MUST match the formal charge of the molecule.** Antechamber
  will silently accept a wrong `--net-charge` and produce non-integer
  net topology charge. Always check the `Charge:` line in the summary
  output — it should be very close to your `--net-charge` value
  (within 1e-3 e).

- **Molecules with metals** (Zn, Fe, Mg coordination) aren't well handled
  by GAFF2 — use dedicated bonded models (MCPB.py) or non-bonded ion
  parameters from `dvbfixer top --ion-set`.

- **Aromatic perception** can fail on unusual heterocycles. If parmchk2
  reports missing parameters, inspect the `.frcmod` (use
  `--keep-intermediate`) and consider providing a `.mol2` input with
  explicit bond orders.

- **PDB hydrogens must be present.** Antechamber doesn't add hydrogens;
  it complains about open valences. Run `dvbfixer prepare` first if your
  input is a heavy-atom-only structure.

- **Gaussian normal termination** is required for the Gaussian RESP path.
  `tail molecule.log` should show `Normal termination of Gaussian`. If
  it failed (SCF convergence, memory, etc.), correct the problem before
  supplying `--gaussian-log`.

- **RESP charges are conformation-dependent.** The geometry that
  Gaussian optimises (and therefore the ESP) reflects the input
  structure. For molecules with flexible torsions, RESP averaged over
  multiple conformers (RESP-C1) is more rigorous but requires multiple
  Gaussian jobs — out of scope for this tool.

- **`-n NAME`**: choose a short, unique identifier and use it consistently
  in `[ molecules ]`.

## See also

- [`top`](top.md) — full system topology; combine its output with
  parametrize's `.itp` files
- [`prepare`](prepare.md) — H repair if the small molecule input has
  no hydrogens
- [Pipelines / small molecule](../pipelines.md#small-molecule-parametrization)

## References

- Wang J, Wolf RM, Caldwell JW, Kollman PA, Case DA. *J Comput Chem*
  25, 1157 (2004) — AM1-BCC and original GAFF.
- Wang J, Wang W, Kollman PA, Case DA. *J Mol Graph Model* 25, 247
  (2006) — antechamber and GAFF2.
- Bayly CI, Cieplak P, Cornell W, Kollman PA. *J Phys Chem* 97, 10269
  (1993) — original RESP methodology.
- Cornell WD, Cieplak P, Bayly CI, Kollman PA. *J Am Chem Soc* 115,
  9620 (1993) — application of RESP to amino acid charges.

## Batch mode

`parametrize` does not support directory batch input because ligand and charge
inputs must be specified explicitly for each parameterization job. See the
[batch support matrix](../batch-mode.md#support-by-tool).
