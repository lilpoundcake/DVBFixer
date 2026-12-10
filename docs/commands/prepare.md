# `dvbfixer prepare`

[User guide](../README.md) · [Command index](index.md) · [CLI reference](../reference/prepare.md)

Repairs missing atoms and places hydrogens. Use it for atom-level preparation;
use [model](model.md) first when missing protein sequence needs explicit loop
modeling, or [zbs](zbs.md) for the combined workflow.

## Quick start

```bash
dvbfixer prepare input.pdb -o prepared.pdb
```

**Input:** a structure with correct chain identities and intended retained components.
Most CLI structure inputs also accept [CIF](../cif-input.md).
**Outputs:** `prepared.pdb` and `prepared.dat`. Keep the sidecar for
[minimization](minimize.md); it records repaired atoms and variant overrides.

## Defaults and limits

- The default `legacy` backend handles the supported protein, glycan, ligand,
  and covalently linked heterogen input classes. This does not mean every
  arbitrary ligand or cofactor can be repaired or parameterized.
- Heterogens are retained and hydrogen addition is attempted. Use
  `--strip-heterogens` to remove them, or `--no-heterogen-h` to retain them
  without adding their H atoms. Waters require `--keep-water`.
- PROPKA selects pH-dependent protein states; MolProbity Reduce selects HIS
  tautomers and detects ASN/GLN flips. A separate `protonate` stage is not required.
- Known explicit input variants and `--mutate` overrides guide hydrogen placement.
- CONECT inference runs by default. Use `--no-infer-conect` only when you intend
  to rely on existing connectivity; inspect covalent links in either case.
- Hydrogen placement is not force-field parameterization. Unknown ligands may
  need [parametrize](parametrize.md) or strict ligand setup in [minimize](minimize.md).

## Usage

### Keep crystallographic waters

```bash
dvbfixer prepare input.pdb --keep-water -o prepared.pdb
```

### Prepare protein only

```bash
dvbfixer prepare input.pdb --strip-heterogens -o protein.pdb
```

Unlike minimize's similarly named option, this removes heterogens from the
prepared structure. Check whether your protein depends on a cofactor or ligand
before choosing it.

### Set pH or a HIS fallback

```bash
dvbfixer prepare input.pdb --ph 6.5 --his-default HID -o prepared.pdb
```

`--his-default` applies when a neutral HIS has no usable Reduce tautomer result.
`--no-propka` and `--no-protassign` disable those individual steps. The
`--cys-ss-pka` setting recognizes PROPKA's disulfide sentinel, not an alternative
CYS pKa. See [cysteine states](protonate.md#cysteine-cys-cym-and-cyx).

### Supply authoritative ligand chemistry

```bash
dvbfixer prepare complex.pdb --smiles 'LIG=C[NH3+]' -o prepared.pdb
```

Replace the example mapping with the actual chemistry of your ligand. Repeat
`--smiles` for different residue names. It supports isolated small molecules
contained in one residue, preserves heavy-atom names and coordinates, and refuses
incompatible/ambiguous graphs or externally covalent residues rather than guessing.

The SMILES selects bond orders, formal charge, and protonation for matching
residues; `--ph` does not titrate those ligands. Unmapped ligands retain automatic
handling. This option requires `legacy` and cannot be combined with
`--strip-heterogens` or `--no-heterogen-h`.

## Mutations

Substitute a residue or delete it using an exact, case-sensitive chain ID:

```bash
dvbfixer prepare input.pdb --mutate A:39:ALA -o substituted.pdb
dvbfixer prepare input.pdb --mutate H:100A:del -o deleted.pdb
```

These are alternative examples. Repeat `--mutate` for multiple changes.
Deletion supports insertion codes; substitution does not. Do not request both
substitution and deletion for the same residue.

Review these consequences before running:

- Changing/removing a glycosylation-site anchor can remove its attached glycan tree.
- Changing/removing a disulfide CYS repairs its surviving partner to CYS and
  removes the broken disulfide annotation.
- A variant-only override such as `A:83:HIP` does not change the parent residue
  and therefore does not trigger parent-change dependency cleanup.
- Affected LINK records are removed with warnings; inspect the remaining partner.
- Internal deletion can leave distant flanking residues. A warning is not proof
  of successful loop closure; inspect the result and consider modeling or pulling.

## Terminal caps

```bash
dvbfixer prepare input.pdb --cap-termini --cap-chain A --cap-chain B \
  --ff amber -o capped.pdb
```

Omit `--cap-chain` to select all protein chains. Use `_` for a blank chain ID.
ACE/NME caps are explicit residues; existing correct caps are retained. Missing
requested chains warn while the selected existing chains are still processed.

## Backend and naming choices

| Choice | Use |
|---|---|
| `--backend legacy` | Default; supports the broadest input classes |
| `--backend tleap-reduce` | Opt-in AMBER pure-protein path; requires tleap and Reduce; rejects non-canonical residues and mutations |
| `--backend chemical-reconstruction` | Experimental canonical heavy repair and validated ff19SB protein/water protonation; optional CCD-defined isolated ligands |
| `--heavy-backend chemical-reconstruction` | Within `--backend legacy`, change the generator of missing heavy atoms in observed protein residues; retain shared hydrogen, ligand, cap and naming handling |
| `--atom-naming gromacs` | Default output naming except for chemical reconstruction |
| `--atom-naming standard` | Native output atom naming rather than GROMACS aliases |

GLYCAM-named glycans are handled using their templates. Protein attachment
residues become NLN/OLS/OLT only when the attached sugar is GLYCAM-named, not
merely because a PDB-named sugar is present. See the [glycoprotein recipe](../pipelines.md#glycoprotein-preparation-with-glycam).

### Chemical reconstruction

```bash
dvbfixer prepare damaged.pdb --backend chemical-reconstruction --keep-water -o repaired.pdb
```

Both chemical routes need the scientific environment. The wheel includes their workers
and pinned CCD sources. To replace only the heavy-coordinate generator, use
`dvbfixer prepare damaged.pdb --heavy-backend chemical-reconstruction --keep-water -o repaired.pdb`.
This mode uses PDBFixer to inventory missing atoms, does not fill missing residues,
and does not retry rejected repairs with PDBFixer. Use fresh output and sidecar paths.
For protein/water inputs, after ordinary H placement it can rotate a newly
generated water-H pair, hydroxyl H or ammonium-H group to clear a short contact
with a reconstructed heavy atom. The heavy atoms stay fixed. A water with an
observed H is excluded from this correction.

For a supported declared Zn/Ca site, pass `--ccd RESNAME FILE SHA256` for the
ion when rebuilding a missing coordinating histidine N (Zn), carboxylate or
amide O (Ca), or the central carbon of a bidentate calcium carboxylate. Keep
the ion, its original `LINK` records with measured distances, and its other
partners. The saved model must retain the coordination geometry and donor
protonation and build with the selected force field. An explicit HIP state
is incompatible with a coordinating neutral histidine.

For the standalone `--backend chemical-reconstruction`:
By default this route uses standard atom names, PROPKA, Reduce and ff19SB. It uses explicit
link evidence; it does not run legacy CONECT inference. Water is dropped unless
`--keep-water` is selected. `--single-gaps` enables singleton internal closure;
longer gaps are not modeled. An ordinary damaged histidine sidechain needs an
explicit `--damaged-his-hip` declaration compatible with whole-file protonation.
For a single missing coordinating ring nitrogen at a supported three-His/water
Zn site, the measured LINK and opposite nitrogen instead specify neutral HID or
HIE. The standalone backend rejects a conflicting HIP declaration.
If an unlinked, TER-terminated protein chain lacks `OXT` and its unambiguous
SEQRES placement has a missing C-terminal suffix, the backend reports the
site and number of absent residues before whole-system protonation. Use
`--free-c-end` only to represent the observed fragment itself as a free
carboxylate; it does not restore the missing sequence.
With `--observed-fragments`, apply that choice to **all** unambiguously
placed, TER-terminated protein chains with a missing SEQRES suffix and
an unlinked carbonyl. Each site and suffix length is reported. Without that
option the default still requires the site-specific declaration.
`--damaged-his-hip` binds the same HIP state through H placement.

For alternate conformers, `--altloc-policy occupancy` (or `first`) applies
the residue-coherent `altlocs` selector in the same run and retains its
SHA-bound report in the reconstruction evidence directory. A changed
selection with pre-existing `.dat` ownership refuses. Combine the policy
with explicit occupied-component and fragment choices as needed. For
unmodified retained input the ff19SB driver reports alternate sites,
partial nonwater components and truncated C-ends before repair; if altlocs
remain unresolved the downstream choices shown are conditional on the
occupancy projection. They are not applied by this inventory.

**Deposited 1JST ATP control.** The explicit `--ff 1jst-deposited-atp`
profile uses ff19SB/phosaa19SB, the installed SIRAH all-atom GAFF2 ATP
template, TIP3P, and nonbonded Mn²⁺. It models ATP⁴⁻ and linked TPO²⁻,
not the ATPγS reported in the paper. It accepts the verified system
assignment (including stock LEaP protein states) and at most one peripheral
TPO/O1P or ATP/N6 deletion. Supply the pinned `--ccd` for ATP, MN and TPO
from the [matched experiment](../research/matched-prepare-real-complexes.md),
`--keep-water --no-propka --no-protassign --ph 7`, and `--clean-conect`
for dangling input records. Existing ownership sidecars, alternate or
partially occupied sites, and other system assignments are not supported.

Read the four outputs together. The PDB retains the measured Mn contacts;
the PRMTOP is the parameter topology. To place the coordinates in particle
order (`repaired.dat` separately records exact additions):

```python
import json
from pathlib import Path
from openmm import unit
from openmm.app import AmberPrmtopFile, PDBFile

pdb = PDBFile("repaired.pdb")
params = AmberPrmtopFile("repaired.prmtop")
order = json.loads(Path("repaired.index-to-serial.json").read_text())
xyz = pdb.positions.value_in_unit(unit.nanometer)
by_serial = {int(atom.id): xyz[atom.index] for atom in pdb.topology.atoms()}
positions = [by_serial[n] for n in order] * unit.nanometer
system = params.createSystem()
```

For linked glycoproteins, explicitly select `--ff amber+glycam` and pass
`--ccd ID CIF SHA256` for **each** retained sugar type. This separate,
3RY6-tested path uses Amber14 protein, GLYCAM_06j-1 and TIP3P-FB water.
It requires a full-occupancy heavy-only input, `--keep-water` if waters
are present, and complete protein heavy atoms. It can place one missing
peripheral sugar oxygen using its local CCD frame. Inferred Asn–sugar
attachments are recorded in the decision report. Output includes a required
`<output-stem>.templates.json` alongside the PDB and `.dat`. To rebuild:

```python
import json
from pathlib import Path
from openmm.app import ForceField, PDBFile

pdb = PDBFile("repaired.pdb")
spec = json.loads(Path("repaired.templates.json").read_text())
templates = {
    r: spec["templates"][f"{r.chain.id}:{r.id}:{r.insertionCode.strip()}"]
    for r in pdb.topology.residues()
}
system = ForceField(*spec["forcefield"]).createSystem(pdb.topology, residueTemplates=templates)
```

For each retained isolated organic ligand type, pass `--ccd ID CIF SHA256`
with a local CCD file and its SHA-256 digest. The CCD defines the microspecies;
the engine adds its hydrogens and computes GAFF2/PySCF RESP parameters. Sulfate
instead takes `--sulfate-prmtop PATH`. General covalent ligands and bonded
metal models are unsupported. No automatic fallback to `legacy` is performed.
An observed isolated full-occupancy chloride can use `--ccd CL CIF SHA256`:
the backend retains its coordinates and verifies its charge and lack of
bonds with the loaded Amber ion template. It does not generate an ion position.
`--ccd ZN ...` and `--ccd CA ...` support **observed, nonbonded** Zn(II)
and Ca(II) sites: Zn with three histidines and one water in a tetrahedral
shell; Ca with six to eight oxygens. Keep coordinating waters. Named LINK
partners must agree with the entire close heavy-atom shell, reported distances,
occupancies and any CONECT records. On readback the PDB retains the LINKs;
Amber represents these contacts by nonbonded interactions, without a covalent
topology edge or a restraint holding those distances during dynamics.

To model a specific partially occupied component as present, supply its
dictionary and `--occupied-component CHAIN:RESID:ICODE:CCD` (for example
`--occupied-component A:178::CL`). The partially occupied atoms must have
one common fraction strictly between zero and one; other atoms may be fully
occupied. The decision records the fraction and atom names, and the deposited
records remain unchanged. Resolve alternate conformers with `--altloc-policy` or separately with `altlocs`.
This choice neither resolves contradictory chemistry nor repairs observed
coordinates. A complete isolated `PO4` can be modeled as the trianion
specified by its CCD; this is a microspecies choice, not a pH prediction.
For an isolated CCD ligand with one missing terminal methyl on a linear
saturated chain, the backend can use three neighboring carbons if the
whole-ligand rigid fit fails. The CCD trans pose must also pass the contact
checks against the retained environment and its staggered alternatives.
A single missing methylene between two observed alkyl carbons can instead
be fitted on the circle defined by the two CCD bond lengths. The rounded
position must satisfy the local angles and contact tests; comparable fits
at separated positions are rejected. This does not reconstruct arbitrary
missing segments of a flexible ligand.

On `legacy`, the same `--ccd ID CIF SHA256` option is **diagnostic only**.
It compares named heavy atoms and elements in each matching saved residue
to the dictionary. A missing atom or an unresolved residue is reported; the
legacy output and exit policy stay unchanged. Without a dictionary, ligand
heavy-atom completeness is unverified. Inventory agreement does not establish
bond orders, chemistry at a covalent linkage, or force-field readiness.

Use new PDB and `.dat` paths. The printed evidence directory retains the
decision, including the reason for a refusal. On success its `accepted/`
contains the verified pair and any supplemental force-field XML; keep these
XML files with the structure to recreate the system. The requested PDB and
`.dat` are copies of the validated pair.

## Options

The [generated reference](../reference/prepare.md) lists all flags and defaults.
The examples above cover common decisions; consult [force fields](../force-fields.md)
before supplying custom `--ff` values.

## The .dat File

The sidecar records added atoms, variant overrides, and mutation cleanup metadata.
Preparation merges matching upstream model metadata so minimize can distinguish
original atoms from rebuilt atoms. Custom output `prepared.pdb` produces
`prepared.dat`; `--dat` can select an explicit path.

Do not reuse a sidecar from an unrelated structure or edit it just to suppress
warnings. Advanced tooling should use the canonical `DatRecord` schema described
in [architecture](../../ARCHITECTURE.md).

## How it works

### Who places hydrogens?

On the legacy path, PDBFixer rebuilds heavy atoms, PROPKA/Reduce analyze the
completed heavy-atom structure, and OpenMM places protein hydrogens with explicit
variants. Supported heterogens use their template or chemistry-specific handling.
The alternative tleap-reduce path delegates heavy atoms to tleap and H to Reduce.

The pipeline also normalizes protein ATOM/HETATM records and malformed connectivity
before scientific parsing. Implementation contracts and repair invariants belong
in the [agent preparation context](../agent/README.md), not in user recipes.

## Batch mode

```bash
dvbfixer prepare --input-dir structures --output-dir prepared --recursive
```

Each structure is processed independently. See [batch mode](../batch-mode.md).

## See also

- [model](model.md) — rebuild missing sequence first
- [minimize](minimize.md) — relax coordinates using the matching sidecar
- [diagnose](diagnose.md) — inspect findings without changing coordinates
- [Pipelines](../pipelines.md) — complete recipes
