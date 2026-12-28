# GUI guide

[User guide](README.md) · [Installation](installation.md) · [GUI Homology](gui-homology.md)

The GUI provides workspace files, two Mol* viewers, and forms for DVBfixer tools.
Choose a [profile](profiles.md) before starting. For server configuration,
see the [GUI README](../gui/README.md).

## Use a hosted GUI

Open the HTTPS address supplied by your operator. Sign in with your individual
token or username and password. Change a temporary password and sign in again.
With password accounts, **My account** opens `/account` for profile details,
storage usage, password changes and signing out other sessions. Save edits
before switching accounts. An expired or changed session can reload the page.

- **OneQ Demo** accepts PDB uploads and offers a smaller tool set. Fetch
  from PDB, trash management and Homology are unavailable.
- **OneQ Full** supports attachments and CPU tools. Available options depend
  on server policy and licensing. Neither hosted profile offers diffusion.
- **Temporary storage** applies to Demo and can also apply to Full. Download
  inputs and results before the container is replaced. Remembering a login
  does not preserve temporary files.

Readers can view and download results. Ask the workspace owner for writer
access to import, edit or submit jobs. See [workspace roles](api/authentication.md#workspace-roles).

## Start the local GUI

Use [Desktop](installation.md#standarddesktop-source-checkout-helper) to install
the scientific environment, Node and built GUI together. For the prefix used in
the installation guide:

```bash
micromamba activate "$HOME/micromamba/envs/dvbfixer-desktop"
dvbfixer gui
```

Or use the installer-created application shortcut (`--desktop-shortcut`) without
activating a shell. No npm setup is needed. The browser opens only after
the local server is ready. Stop with Ctrl+C or `dvbfixer gui --stop`.
See [Desktop launch](commands/gui.md) for local ports, logs and startup errors.
Already have a scientific environment? Run `python3 scripts/install_dvbfixer.py --extend`,
select it by number and choose **GUI only**, or **Desktop** to complete the whole
profile. The [component installation guide](installation.md#add-a-profile-or-gui-to-an-existing-environment)
explains the dependency preview and confirmation.
If a full Desktop request conflicts with an existing conda Open Babel stack, the
installer can explicitly switch to **GUI only** without replacing Open Babel;
this does not qualify the environment as a complete Desktop scientific profile.
Keep the terminal running while using a terminal-launched session. Contributors
editing the GUI should use the separate [source-development instructions](../gui/README.md#source-development),
not additional setup steps for the installed application.

## 1. Create or choose a workspace

**Library** lists workspaces. **Workspace** shows files belonging to the active
workspace. A workspace also retains tool settings, generated outputs, and Homology
workflows; switching workspaces changes that context.

Use **Import** or drop files onto Workspace. Import PDB or CIF/mmCIF
structures and, when needed, FASTA sequences or supporting files.

Choose **Import ▾ → Fetch from PDB…** to download from RCSB into the current
workspace. Enter IDs separated by spaces, commas or newlines. Choose the
asymmetric unit or a numbered biological assembly and mmCIF (default) or
legacy PDB where available. The GUI server contacts `files.rcsb.org` and
records the source URL and download time. Existing filenames are preserved.
Each ID has its own status. The optional viewer action opens the first
successful import in the selected A/B viewer.

With a remote server, imported files are uploaded to that server. With the default
local server, they stay on the same machine. Do not expose a development server
publicly; administrators should follow the [deployment guide](deployment.md).

## 2. Find and open files

- Category icons distinguish structures, reports, and other artifacts.
- Format badges reflect the real file path, not an editable display name.
- Hover over a row for its path and recorded provenance.
- **Show structures only** retains PDB, CIF/mmCIF, and other recognized structure
  formats. **Show all files** restores the remaining files without changing order.
- Load a structure into viewer A or B. Each viewer shows its own filename;
  use the second viewer to compare input and output.
- Open text-like artifacts in **Text Files**. Reports and logs are separate from
  coordinate files.

## 3. Run a tool

Open the **DVBfixer** panel, choose a command, and select its workspace input.
Use the [command index](commands/index.md) to decide which tool fits your task.
Set the options, run the command, and inspect its status and output.

Most tools run as managed jobs with persistent status and cancellation.
**Atom Names** uses a synchronous conversion request instead. Its optional
**Infer Protonation** checkbox is off by default and reads existing hydrogen
patterns; it does not predict pKa or rebuild hydrogens. **Dry Run** analyzes
without publishing a converted PDB. See [Atom Names](commands/atom-names.md).

## 4. Review and save results

Read the tool's report and run log, then load the resulting structure into the
other viewer. A completed job can still have scientific warnings: inspect
diagnostic findings and the affected regions before using the output.

Use a file's context menu to download it. Download a workspace from Library
as a `.tar.gz` archive. Rename and reorder files without relying on display names
to identify their format. Shift and Cmd/Ctrl support multi-selection.

Desktop accepts attachments with any extension, including files without an
extension. Unknown formats download when opened. Reserved metadata names,
upload limits and workspace quotas still apply.

Command pickers filter workspace files by input type. For example, Cluster
selects a topology and a trajectory separately. For SALIGN, select at least
two templates and enter each chain ID with its original case. For Component Info, enter the
CCD ID directly and select a CCD CIF file (or use online lookup on Desktop).
Desktop and OneQ Full share the form schema. The server limits choices
according to installed runtimes and licensing. A new GUI server checks that
the CLI release matches its package version; restart after updating both.

On Desktop or Full, open **Trash** at the bottom of Library or Workspace to restore a file or
workspace, delete individual entries permanently, or empty the trash across
your workspaces. The arrow beside the title opens a separate tab. Restore a
deleted workspace first to access its file trash. Desktop keeps deleted items
until you explicitly remove them. In password mode, check the retention
period before relying on recovery. Moving files to trash still uses quota.
Internal manifests and temporary helper
files stay hidden from ordinary file pickers.

### Compact run storage

Workspace shows **one collapsible group per run**, rather than a flat list of
every intermediate file. Expand a group to open its outputs, summary and diagnostic
archive. The download button on the group saves all archived diagnostics at once.
Imported source files remain independent rows. The structures-only filter also
applies inside run groups.

Click a run's label to select its files; Ctrl/Cmd adds or removes groups/files,
and Shift selects a range. The arrow independently expands or collapses the run
without clearing selection. Right-click a group (including a collapsed one) for
its context menu; right-clicking an already selected group or file preserves the
current multi-selection. Trash actions apply to the selected files, not to the
whole workspace or unregistered run bookkeeping.

All managed DVBfixer commands and Homology modeling, MSA and structural fitting
use the same storage policy:

- Declared results, numbered output candidates and companion files remain
  directly accessible at their original paths. A diffusion publication bundle
  remains intact, including its digest-bound sidecars and reports.
- Additional requests, masks, motifs and intermediate structures are compressed
  into `diagnostics.tar.gz`, with an embedded file-size/SHA-256 manifest. Archive
  verification completes before the unpacked diagnostic copies are removed.
- `run-summary.json` records the status, outputs, archive inventory and any
  packaging warning. Job records and stdout/stderr logs remain available to the
  run history; runtime cache/home/scratch trees are not copied into publications.
- Failed and cancelled runs retain diagnostic evidence; their partial structures
  are not published as usable outputs. Scientifically rejected diffusion
  candidates remain labelled and are never automatically loaded as accepted ones.
- If packing fails, diagnostics remain unpacked and the summary records the
  warning. Storage quotas and access controls still apply.

The dedicated Atom Names and Altlocs APIs already publish bounded single-result
artifacts; they retain their existing contracts and appear in the same run groups.
Read-only analysis/dry runs do not create extra output artifacts. Existing run
files are grouped visually only: this does not migrate or delete historical data.

For offline inspection, download and extract `diagnostics.tar.gz` with a standard
archive utility. No automatic archive extraction is performed by the server.

## Alternate locations

Use **DVBfixer → Altlocs** to analyze a structure, choose a policy and review
exactly one checkbox per alternate residue. **Keep** focuses that state in
the primary Mol* viewer. Click a row to preview a different state without
changing the checkboxes. Apply creates a new
single-state PDB and retains a selection report; source coordinates and occupancy
are unchanged. See [altlocs](commands/altlocs.md) for policy and connectivity rules.

## Homology modeling

For target sequences, templates, alignment editing, selected template regions,
and model generation, follow the [GUI Homology workflow](gui-homology.md).
Start with MODELLER; experimental diffusion requires separately installed runners
and has profile-specific limits.

## If something fails

On a hosted server, check Job Monitor before submitting again. For an
upload or quota error check [profile limits](profiles.md). Send the operator
the time, job ID and request ID if available. Omit credentials. For local
installations:

1. Read the selected tool's log and diagnostic report.
2. Run `dvbfixer doctor` in the environment used to start the server.
3. If an executable was just installed, restart the server to refresh its `PATH`.
4. Check [troubleshooting](known-issues.md) and the relevant command guide.
