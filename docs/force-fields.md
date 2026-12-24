# Force fields in dvbfixer

[User guide](README.md) · [Command index](commands/index.md) · [Recipes](pipelines.md)

`dvbfixer` uses OpenMM's bundled force fields for every energy-based step (`prepare`, `minimize`, `protonate`, `pull`, `zbs`). To spare you from typing raw XML paths, all of those tools accept a short-name alias via `--ff <name>`, and by default they auto-detect the right FF from the input's residue names.

`top` (GROMACS topology generation) uses a **different** short-name namespace — see [Two `--ff` namespaces](#two---ff-namespaces-side-by-side) below.

## `--ff` for OpenMM-using tools

Applies to: `prepare`, `minimize`, `protonate`, `pull`, `zbs`.

### Short-name aliases

| Short name       | Expands to (OpenMM XMLs)                                                                              | When to use                                                                                          |
|------------------|-------------------------------------------------------------------------------------------------------|------------------------------------------------------------------------------------------------------|
| `auto`           | (chosen by auto-detection — see below)                                                                | **Default** for every tool.                                                                          |
| `amber`          | `amber19/protein.ff19SB.xml`, `amber19/tip3p.xml`                                                     | Plain protein, ff19SB. Same as `amber19`.                                                            |
| `amber19`        | `amber19/protein.ff19SB.xml`, `amber19/tip3p.xml`                                                     | Explicit ff19SB.                                                                                     |
| `amber14`        | `amber14/protein.ff14SB.xml`, `amber14/tip3p.xml`                                                     | Older ff14SB. Needed as base for GLYCAM.                                                             |
| `amber+glycam`   | `amber14-all.xml`, `amber14/GLYCAM_06j-1.xml`, `amber14/tip3pfb.xml`                                  | Glycoproteins with GLYCAM-named residues (NLN/OLS/OLT, 3-char sugar codes like UYB/4YB/VMB).         |
| `amber14+glycam` | same as `amber+glycam`                                                                                 | Alias.                                                                                               |
| `amber+lipid`    | `amber14-all.xml`, `amber14/tip3p.xml` | The aggregate already includes Lipid17 phospholipids. |
| `amber+nucleic`  | `amber14-all.xml`, `amber14/tip3p.xml` | The same aggregate includes OL15 DNA and OL3 RNA. |
| `charmm`         | `charmm36.xml`, `charmm36/water.xml`                                                                  | CHARMM36 (covers protein + carbohydrates + lipids + nucleic acids natively). Same as `charmm36`.     |
| `charmm36`       | `charmm36.xml`, `charmm36/water.xml`                                                                  | Explicit CHARMM36.                                                                                   |
| `charmm2024`     | `charmm36_2024.xml`, `charmm36_2024/water.xml` | CHARMM36 release (2024) with matching water parameters. |

Neutral peptide caps are supported as explicit `ACE` and `NME` residues.
AMBER XML files provide these templates directly. For CHARMM, dvbfixer loads
an explicit-residue bridge equivalent to CHARMM36's ACE and CT3 patches when
caps are present, avoiding ambiguity with OpenMM's merged terminal templates.

You can also pass **explicit XML paths** for backward compatibility:

```bash
dvbfixer minimize input.pdb --ff amber14-all.xml amber14/tip3p.xml -v
```

Any argument containing `.xml` or a path separator is treated as an explicit list and passed straight to `openmm.app.ForceField(*paths)` unchanged.

### Auto-detection rules

With `--ff auto` (the default), DVBFixer scans ATOM and HETATM residue names
and reports the detected components. The first matching row selects the bundle:

| Input evidence | Selection | Parameters available |
|---|---|---|
| CHARMM-specific markers | `charmm` | CHARMM36 and matching water |
| GLYCAM or recognized PDB sugars | `amber+glycam` | Amber14-all, GLYCAM 06j-1 and TIP3P-FB |
| Lipid17 residue, including a lipid plus DNA or RNA | `amber+lipid` | Amber14-all and TIP3P |
| DNA or RNA | `amber+nucleic` | Amber14-all and TIP3P |
| Otherwise | `amber` | ff19SB and TIP3P |

For example, `ALA`, `NAG`, `DA`, `U` and `POPC` together select
`amber+glycam`. Amber14-all already contains **ff14SB, DNA.OL15, RNA.OL3
and Lipid17**. Supplying the individual XML files again can cause duplicate
template errors. Glycan detection changes the protein field from the usual
ff19SB to ff14SB. Loading these resources does not add a solvent box.

DNA markers are `DA`, `DC`, `DG`, `DT`; RNA markers are `A`, `C`, `G`, `U`.
Both accept AMBER `3` and `5` suffixes. Lipid17 markers include `CHL1` and
the phospholipid names in [the residue registry](../src/dvbfixer/residue_registry.py).
Preserve all four letters (e.g. `POPC`): a truncated `POP` is ambiguous.
The scan does not infer a membrane from geometry. Unknown names are listed
as possible ligands. They can also be modified residues or unsupported ions.
Template matching and any ligand parameterization happen separately.

**CHARMM markers** (any hit → `charmm`, unambiguous FF-prep signal):

- **Protonation variants**: `HSD`, `HSE`, `HSP`, `ASPP`, `GLUP`, `LSN`
- **CHARMM-GUI 4-char sugars**: `BGLC`, `AGLC`, `BMAN`, `AMAN`, `BGAL`, `AGAL`, `BFUC`, `AFUC`, `BGLCNA`, `AGLCNA`, `BGALNA`, `AGALNA`, `ANE5`, `BNE5`, `ANE5AC`, `BNE5AC`, `AIDO`, `BIDO`
- **Ceramides**: `CER1`, `CER160`, `CER180`, `CER181`, `CER2`, `CER200`, `CER220`, `CER240`, `CER241`, `CER3E`

**GLYCAM markers** (any hit → `amber+glycam`):

- **Glycoproteins**: `NLN`, `OLS`, `OLT`
- **Reducing-end caps**: `ROH`, `OME`, `TBT`, `CMET`
- **Sugar residues**: any 3-char resname matching the GLYCAM `[linkage][sugar][anomer]` pattern — e.g. `4YB`, `UYB`, `VMB`, `0YA`, `0SA`, `2MA`

**PDB Chemical Component Dictionary sugar names** (since 0.7.6): `NAG`, `NDG`, `BMA`, `MAN`, `FUC`, `FUL`, `GAL`, `BGC`, `GLC`, `SIA` (etc.). These appear in raw crystal PDBs, in GLYCAM output *before* renaming, and in CHARMM-GUI output *before* CHARMM renaming. Neither `amber14+GLYCAM` nor `charmm36.xml` has templates for these bare PDB names — but rather than surrendering to the plain `amber` default, `detect_ff_from_pdb` now auto-selects `amber+glycam` and the pipeline auto-converts the sugar names to GLYCAM canonical naming (via `dvbfixer convert`'s machinery) before the FF is applied:

```text
FF: amber+glycam  (PDB-standard sugar name(s) detected (NAG); GLYCAM required; protein: ALA; glycan: NAG; DNA: DA; RNA: U; lipid: POPC)
  → amber14-all.xml amber14/GLYCAM_06j-1.xml amber14/tip3pfb.xml
FF bundle: amber14-all includes ff14SB, DNA.OL15, RNA.OL3 and Lipid17
```

Pass `--ff charmm` explicitly if you actually want the CHARMM path for
these ambiguous names (`dvbfixer convert --to-charmm` first).

**Precedence when both CHARMM and GLYCAM markers appear** (rare — hand-assembled structures): CHARMM wins, because CHARMM protonation names are unambiguous full-file-prep signals.

**Upgrade behaviour**: if you explicitly asked for `amber` (or `amber14` / `amber19`) but the input clearly has CHARMM or GLYCAM markers, dvbfixer *upgrades* your choice and prints why:

```text
FF: amber+glycam  (upgraded from 'amber' → 'amber+glycam' because GLYCAM
   residue(s) detected (4YB, NLN, VMB))
  → amber14-all.xml amber14/GLYCAM_06j-1.xml amber14/tip3pfb.xml
```

Downgrading (e.g. `--ff charmm` on a plain-protein input) is respected — no auto-override.

### The startup banner

The OpenMM selection banner shows the resolved choice:

```text
FF: <alias>  (<reason or explicit selection>)
  → <expanded XML list>
```

The GUI summarizes these messages in **Force field selection and coverage**
after the job. Before optimization, Minimize uses OpenMM system construction
to check the final topology with its actual patches and ligand generators.
It checks the particle count and reports the residues included. On failure,
a separate strict template diagnostic lists up to ten unmatched residues.
Strict matching checks external bonds and may differ from the run's matching
policy. A warning about excluded residues means those components did not
participate in that minimization, even if they are present in the final PDB.
Pull excludes non-protein heterogens by design. Check warnings as well as
the final job status. Successful system construction alone does not validate
the input chemistry, membrane geometry or suitability of simulation conditions.

### Overriding

- `--ff auto` — explicit auto-detection (also the default).
- `--ff <short-name>` — pick a specific alias.
- `--ff <xml> [<xml> …]` — pass raw OpenMM XML paths verbatim.

### Adding a new short name

Edit `FF_ALIASES` in `src/dvbfixer/ffutils/__init__.py`:

```python
FF_ALIASES = {
    ...
    'my-ff': ['some/openmm.xml', 'some/water.xml'],
}
```

If the new FF has residue names that unambiguously identify it, extend the marker sets (`_CHARMM_MARKERS`, GLYCAM residue lists, etc.) and add a branch to `detect_ff_from_pdb`.

## `--ff` for `top` (GROMACS topology)

Applies to: `top` **only**. Different namespace — it doesn't load OpenMM XML files. Instead, it parses **bundled GROMACS FF directories** via the RTP parser in `rtp_parser.py`. Source/editable checkouts use `FF/*.ff/`; wheels install the same complete trees under the active environment's `share/dvbfixer/FF/` directory and resolve them automatically.

| `top --ff` value | What it loads                                          |
|------------------|--------------------------------------------------------|
| `amber`          | `FF/amber99sb-ildn-lipid21.ff/` — AMBER99SB-ILDN + Lipid21 |
| `amber19sb`      | `FF/amber19sb.ff/` — official GROMACS `v2026.3` ff19SB port; explicit opt-in, fail-closed protein-only |
| `charmm`         | `FF/charmm36_ljpme-jul2022.ff/` — CHARMM36 with LJ-PME    |

`amber` remains the default and retains its existing Lipid21, custom `--ff-dir`,
and reviewed ion-substitution behavior. `amber19sb` is not an OpenMM alias and
does not change `amber19`/`amber` in the OpenMM namespace. It accepts canonical
protein residues, AMBER protonation variants, HYP/CHYP, ACE/NME caps, water,
and simple Na/K/Cl ions. It rejects nucleic acids, glycans, lipids, PTMs,
arbitrary ligands, and coordinated metals before writing output. `--acpype`
remains the separate AMBER14+GLYCAM route and cannot be combined with
`--ff amber19sb`.

Amber19SB uses only exact upstream water/ion pairs: `opc`, `opc3`, `spc`,
`spce`, `tip3p`, and `tip4pew`, each with its same-name `ions_*.itp`. Cross-pairs
and `tip4p` are rejected. See the complete
[provenance and compatibility audit](provenance/amber19sb-gromacs.md).

## `--target-ff` for `atom-names`

`atom-names` has its own naming-dialect selector: `amber`, `amber19sb`, or
`charmm`. Use `amber19sb` before `top --ff amber19sb`; it preserves ff19SB's
`O`/`OXT` C-terminal atoms and PDB-style ACE/NME names. The legacy `amber`
target instead emits the `OC1`/`OC2` and cap spellings required by
`amber99sb-ildn-lipid21.ff`. This conversion changes names only and does not
replace `top`'s force-field compatibility checks.

## Two `--ff` namespaces (side-by-side)

| Aspect                 | OpenMM tools (`prepare`, `minimize`, `protonate`, `pull`, `zbs`) | `top`                                          |
|------------------------|------------------------------------------------------------------|------------------------------------------------|
| Backend                | OpenMM `ForceField(*xmls)`                                       | GROMACS RTP parser (bundled `FF/*.ff/` dirs)   |
| Short names            | `auto`, `amber`, `amber+glycam`, `charmm`, `charmm2024`, …       | `amber`, `amber19sb`, `charmm`                 |
| Explicit path          | `--ff a.xml b.xml …`                                             | `--ff-dir /path/to/custom.ff/`                 |
| Auto-detection         | Yes (this doc)                                                   | No — user picks                                |
| `charmm` maps to       | `charmm36.xml` + water XML                                       | Full bundled CHARMM36 RTP directory            |

The two are separate because they consume completely different file formats: OpenMM parses XML; GROMACS parses `.rtp` / `.atp` / `.itp`. The bundled GROMACS FF dirs let dvbfixer emit topologies that don't need any external FF installation on the target machine. CI builds both wheel and source distribution, installs the wheel into a clean environment, and verifies all descriptor roots and required RTP/ITP inventories there.

## Handling arbitrary unknown ligands

Standard force fields do not have templates for every deposited molecule. The
safe route depends on the component, and a matching residue name alone is not
enough: OpenMM must also match the exact atom and bond graph.

Use repeatable `--extra-ff FILE` with `minimize` or `zbs` to append validated
OpenMM XML parameters after the selected base force field. This is the intended
route for retained complex cofactors and project-specific templates.

### Real force-field parameters — `minimize --parametrize-ligands`

Runs the same pipeline as `dvbfixer parametrize` (antechamber → parmchk2) on each unknown residue in the input, wraps the result in an `openmmforcefields.generators.GAFFTemplateGenerator`, and registers it on the OpenMM ForceField before `createSystem`.

```bash
dvbfixer minimize protein_with_ligand.pdb --parametrize-ligands -v
# Output includes:
#   [lig_params] extracted LIG (24 atoms)
#   [lig_params] built GAFF2 templates for: LIG (cache: ~/.cache/dvbfixer/lig_params/gaff_ligands.json)
```

- Uses AMBER GAFF2 + AM1-BCC charges via `antechamber`. Same charge model as `parametrize`'s default (`-c bcc`).
- Cached on disk between runs (default cache: `~/.cache/dvbfixer/lig_params/`; override with `$DVBFIXER_LIG_CACHE`).
- Requires `openmmforcefields`, `openff-toolkit`, and AmberTools (`antechamber`, `parmchk2`) in the env.
- **Scope**: isolated organic small molecules. Cross-residue bonds do not get
  parameters. HEM, FAD, FMN, NAD, and related complex cofactors are rejected
  from generic GAFF and require a validated `--extra-ff` template (or explicit
  `--strip-heterogens`). Metal-containing components are also outside this
  generic route.
- Forwarded by `zbs --parametrize-ligands` to the minimize step. Since 0.7.10, `minimize` also auto-attempts this (non-strict) for eligible unknown organic heterogens, even without the flag. Unknown complex cofactors raise even in non-strict mode.

### Optional OpenBabel geometry refinement — `--obminimize-refine`

This **post-minimize refinement pass** runs AFTER OpenMM finishes. It applies
OpenBabel UFF / MMFF94 / GAFF to the whole system or selected heterogens without
OpenMM residue-template matching during the post-pass. It still requires a
successful preceding OpenMM stage and valid input chemistry. It is not a
guarantee of improved complex geometry.

```bash
# OpenBabel obminimize (UFF by default; handles N-glycosidic angles correctly)
dvbfixer minimize input.pdb --no-solvent --obminimize-refine --refine-heterogens-only -v
```

- This is an explicitly requested geometry experiment, not a way to bypass
  unavailable OpenMM parameters. Independently inspect bonds, stereochemistry,
  clashes and pocket contacts afterwards.
- Large systems can auto-switch to heterogens-only; read the run log.
- **`--refine-heterogens-only` interface caveat**: the anchor backbone stays
  fixed, while its sidechain can move with the heterogen. The remaining protein
  environment is omitted. This is not joint pocket relaxation; inspect contacts
  independently. Whole-system refinement includes the surroundings where supported.
- **Not a replacement** for `--parametrize-ligands`: OpenBabel refinement does
  not produce MD-ready parameters or establish joint pocket relaxation. There is
  no general guarantee of improvement on the preceding GAFF2/OpenMM result.

xTB refinement and its managed dependency were removed. The [completed
investigation](research/probe-xtb-followup.md) found no passing profile for the
tested complex-polishing schemes; a package upgrade alone did not resolve the
problem. See [ADR 0012](adr/0012-remove-xtb-refinement-and-repair-probe.md).

#### Technical scope of the external post-passes

Implementation: `src/dvbfixer/minimize/refine.py`, called after the main
minimization in `src/dvbfixer/minimize/pipeline.py`.

| Property | Current implementation |
|---|---|
| Quantum methods | No electronic-structure optimization is selected by this post-pass |
| Open Babel method | UFF by CLI default; selectable MMFF94 variants/GAFF, with fallback to UFF on applicable setup failures |
| Data passed to Open Babel | Topology/coordinates through PDB or the Python API; OpenMM force-field parameters and restraint tiers are not transferred |
| Heterogens-only selection | All non-protein, non-solvent/ion residues plus complete covalently linked anchor residues; not an independently pocket-conditioned calculation per ligand |
| Protein context | No distance-selected shell of pocket residues, electrostatic embedding or QM/MM coupling |
| Whole-system selection | The supplied topology/positions are optimized with the external method; OpenMM restraint tiers are not inherited |

**This is real geometry optimization, but not a dedicated protein-aware or
quantum ligand optimization protocol.** Its capability must not be confused
with the separate PySCF/PSI4 RESP workflows. Historical xTB GFN-FF experiments
also used a classical force field, not GFN2-xTB electronic-structure optimization.

For covalent anchors, the extractor includes the entire anchor residue. For
ASN/SER/THR families it fixes selected backbone/CB-region atoms while leaving
the linkage-side group movable; unrecognized anchor residues are fixed in full.
This limited context is not a complete, chemically capped model of the pocket.
For a noncovalent ligand no protein anchor is added. Multiple extracted
heterogens may interact with each other while the surrounding protein is absent.

The post-pass changes coordinates independently of the preceding OpenMM
objective. A lower external-method energy cannot establish better pocket fit,
hydrogen bonding, stereochemistry or overall preparation quality. In particular,
protein atoms omitted from the subsystem exert no steric or electrostatic
forces, so ligand motion can introduce clashes when merged back into the protein.

During merging, DVBFixer retains original coordinates for fixed anchor atoms
and copies optimized coordinates for movable subsystem atoms. Restoring anchors
after optimization does not repair geometry optimized relative to a drifting anchor.
Missing executables and some failures warn and retain pre-pass coordinates;
successful CLI completion alone does not prove that refinement ran or converged.

Compare with an OpenMM-only baseline and inspect internal geometry, covalent
junctions, fixed atoms and full-complex contacts. The historical
[review checklist](plans/environment-dependency-audit.md#b12-xtb-на-карандаше-проверить-до-решения-об-установочном-профиле)
led to the completed xTB investigation and removal decision; it is not an active
installation-profile proposal.

### Which to use?

| Need                                                      | Use                                        |
|-----------------------------------------------------------|--------------------------------------------|
| Isolated ligand, want real FF params for MD               | `--parametrize-ligands`                    |
| Heme, flavin, metal complex, or covalently attached cofactor | Validated `--extra-ff FILE`; otherwise strip explicitly |
| Protein-ligand INTERFACE geometry matters (H-bonds, contacts) | `--parametrize-ligands` (whole system optimised together; do NOT rely on `--strip-heterogens` or `--refine-heterogens-only` which leave the interface unrelaxed) |
| Explicitly experiment with ligand-internal geometry | `--obminimize-refine`; independently inspect the result and the pocket |
| Glycan tree with PDB names (NAG/BMA/MAN)                  | `dvbfixer convert --to-amber` first        |
| Glycan tree with CHARMM-GUI names (BGLC/BMAN/…)           | `--ff charmm` (auto-detected)              |
| Glycan tree with GLYCAM names (4YB/UYB/…)                 | `--ff amber+glycam` (auto-detected)        |

**About `--strip-heterogens` (opt-in) and its auto-fallback**: this mode runs the OpenMM minimize on protein only and splices the heterogens back at their raw INPUT coordinates. The protein has moved by then, so the protein-ligand interface (H-bonds, close contacts) can end up strained. The tool now emits a WARNING in both cases; if the interface matters to you, use `--parametrize-ligands` instead.

Lipid residue names are particularly unsafe as template selectors. For
example, a deposited LBN can describe POPC chemistry while using an entirely
different atom-name scheme from an installed POPC template. DVBfixer applies
generic connectivity-based phosphate and quaternary-ammonium charge rules when
building an isolated ligand, but does not blindly rename such lipids. See the
[parameterization policy](domain-model.md#parameterization-policy).

## Water models

The OpenMM aliases pick a default water XML that matches the FF (e.g. `amber` uses `tip3p`, `amber+glycam` uses `tip3pfb`). If you need a different water model, pass the water XML explicitly:

```bash
dvbfixer minimize input.pdb --ff amber19/protein.ff19SB.xml amber19/opc.xml
```

For `top`, water is a separate `--water` argument and ions come from
`--ion-set`; the selected topology descriptor validates the combination. The
global parser accepts the union of backend choices, including `opc3`, but each
backend rejects unsupported values before output. See [`top`](commands/top.md).

## Examples

```bash
# Default: auto-detect
dvbfixer minimize glycoprotein.pdb -v
# → FF: amber+glycam  (GLYCAM residue(s) detected (4YB, VMB))
#   → amber14-all.xml amber14/GLYCAM_06j-1.xml amber14/tip3pfb.xml

dvbfixer minimize plain_protein.pdb -v
# → FF: amber  (no non-standard residues detected)
#   → amber19/protein.ff19SB.xml amber19/tip3p.xml

# Force CHARMM
dvbfixer prepare input.pdb --ff charmm -v

# Force a newer CHARMM release
dvbfixer minimize input.pdb --ff charmm2024 -v

# Backward-compat: explicit XML paths still work
dvbfixer minimize input.pdb --ff amber14-all.xml amber14/tip3p.xml -v

# Whole pipeline with a specific FF
dvbfixer zbs input.pdb --ff amber+glycam -v
```

A force-field family name or a matching residue name is not proof of complete
parameter coverage. Incomplete cofactors require an explicit structural repair
decision as well as parameters; neither `--extra-ff` nor a universal-force-field
post-pass supplies absent atoms. Current template screening starts from names,
with atom/bond matching deferred to OpenMM. See the [domain boundaries](domain-model.md)
and [relaxation research](research/whole-complex-relaxation.md) for the verified
FAD example and proposed alternatives; geometry regularization is not a shipped
minimization backend.
