# Batch mode

[User guide](README.md) · [Command index](commands/index.md) · [Troubleshooting](known-issues.md)

Batch mode runs one supported single-structure command independently for every
`.pdb`, `.ent`, `.cif`, or `.mmcif` file in a directory (`split` also accepts `.gro`). Outputs are
written under a separate directory; `--recursive` preserves relative paths and
processing continues after individual failures unless `--fail-fast` is used.

```bash
dvbfixer zbs --input-dir structures --output-dir fixed --recursive --no-solvent
```

The shared keys are `--input-dir DIR`, `--output-dir DIR`, `--recursive`, and
`--fail-fast`.

For `diagnose`, `rename` and `puppet` on POSIX, `--batch-workers 2` through `4` can
process a flat directory of regular PDB/ENT files in parallel. Use the
default command options for `rename` and `puppet` and a new output directory outside the input
tree. Its parent must exist and support hard links. Keep logs outside
both trees. Use one worker (the default) for recursion, CIF and other
commands. See [worker constraints and
measurements](research/performance-batch-workers.md).

`diagnose` accepts report options and `--fail-fast` with multiple workers:

```bash
dvbfixer diagnose --input-dir structures --output-dir reports --format json --batch-workers 2
```

Reports are published in input order. With `--fail-fast`, the first report
with errors is retained and later speculative results are discarded.
Use one worker to prevent later files from starting. See
[parallel diagnostics](research/performance-scientific-batch.md).

Shared keys use exact option matching. In particular, `-o` and `--output`
remain subcommand output options and are not accepted as abbreviations for
`--output-dir`, regardless of their position in the command. This makes both
forms below unambiguous:

```bash
dvbfixer prepare input.pdb --output prepared.pdb
dvbfixer prepare --input-dir structures --output-dir prepared
```

Positive/non-negative numeric constraints and structured selector syntax are
validated once by each subcommand's parser before batch processing begins, so
an invalid shared invocation cannot fail differently from file to file.

## Measuring elapsed time

Use `--timings` for a table on stderr, `--timings-json PATH` for a new JSON
file, or both. Choose a separate report path in an existing directory.

```bash
dvbfixer model input.pdb --timings --timings-json model-times.json
dvbfixer zbs input.pdb --no-solvent --timings
```

The timer starts just before command-module import. It excludes Python startup,
GUI queue time, final log draining and writing the timing report. `execute`
includes input normalization. Repeated calls are aggregated across the invocation,
including all files in a batch. **Self** excludes timed child stages; **Incl.**
includes them. Sum self times to recover the total. The JSON fields are
`total_seconds` and `stages[]` (`name`, `calls`, `self_seconds`,
`inclusive_seconds`). Reports can include partial work after a command fails.

All commands report import and execution time. Detailed stages cover MODELLER,
ZBS, preparation, minimization, diagnostics and the diffusion pipeline.
See the [performance review](research/performance.md) for measurements and limits.
`modeller.initial` counts serial initial models; each `modeller.loops` call
covers preparation for one successful initial model and any refinement
batches dispatched during that call. A batch can include variants from
several initial models. With parallel sampling,
`modeller.parallel_initial` and `modeller.parallel_loops` measure the
parent's elapsed time per batch, including worker startup. Their call
counts refer to batches, and the log gives candidate counts.
Homology reports retries separately under `modeller.no_loop_retry`.
For managed GUI jobs, expand **CLI timings** in Job Monitor to see up to eight
stages with the highest self time. Older jobs may have no timing data.

## Support by tool

| Tool | Batch input | Notes |
|---|---:|---|
| `split` | Yes | Accepts PDB, ENT, CIF/mmCIF, and GRO files. |
| `renumber` | Yes | Renumbers each structure independently. |
| `model` | Yes | Models each structure independently. Diffusion uses a separate output directory per input and runs sequentially. |
| `pull` | Yes | Pulls each structure independently. |
| `prepare` | Yes | Prepares each structure independently. |
| `minimize` | Yes | Minimizes each structure independently. |
| `protonate` | Yes | Protonates each structure independently. |
| `rename` | Yes | Renames each structure independently. |
| `convert` | Yes | Converts each structure independently. |
| `conect` | Yes | Rebuilds connectivity for each structure independently. |
| `puppet` | Yes | Applies the requested operation to each structure independently. |
| `diagnose` | Yes | Writes one diagnostic report per structure. |
| `zbs` | Yes | Runs the selected ZBS stages independently per structure. |
| `top` | No | Requires one explicit input per invocation. |
| `atom-names` | No | Requires a single PDB/ENT input and explicit output for conversion. |
| `altlocs` | No | Select states for one explicit source with source-specific overrides. |
| `transplant` | No | Its source/target relationship is not a directory batch operation. |
| `cluster` | No | Operates on an explicitly selected trajectory or structure set. |
| `parametrize` | No | Requires explicit ligand/parameterization inputs. |
| `component-info` | No | Queries one explicitly selected CCD component. |
| `reconstruct-component` | No | Requires one exact component identity and one pinned CCD authority. |
| `homology` | No | Requires explicit query, template, and alignment relationships. |
| `msa` | No | Operates on an explicitly selected sequence set. |
| `salign` | No | Operates on explicitly selected structures/sequences. |
| `doctor` | No | Checks the installation once; it has no structure input. |
| `gui` | No | Launches or stops one installed Desktop GUI/data-directory instance. |

Every tool repeats its status in `dvbfixer TOOL --help` and in its command
guide. Passing `--input-dir` to an unsupported tool fails with a message that
lists the supported commands.

## Findings versus failures

Processing continues after individual failures by default. `--fail-fast` stops
at the first failure. Each input has separate outputs and a success/failure
summary; recursive mode preserves relative directory layout.

For `diagnose`, exit status `1` means analysis completed with ERROR-severity
findings. Batch output labels these as `FINDINGS` rather than execution failures
and points to the per-structure report.

## Run logs

Every command, including those without folder input, accepts `--log-file PATH`:

```bash
dvbfixer prepare input.pdb -o prepared.pdb --log-file prepare.log
```

Logs append a versioned UTC header and capture Python and inherited child-process
stdout/stderr while retaining terminal output. Log files have no terminal color
escapes. Actual warnings/errors are repeated in a deduplicated final summary,
including during exception cleanup; clean runs have no empty warning banner.

## Final numbering

`renumber`, `model`, and `zbs` accept `--number-from-1`. This shifts each final
chain to start at protein residue 1 while preserving internal gaps and relative
heterogen numbering. ZBS applies it only to final output, before postflight
diagnostics; intermediate sidecar identifiers remain unchanged.
