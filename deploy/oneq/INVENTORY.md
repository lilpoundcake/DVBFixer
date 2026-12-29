# OneQ image inventory and review

Review the actual image by digest. Keep inventory exports, notices, build
logs, source revision and distribution decisions together. The repository
notice index covers multiple installations; a package entry alone cannot
establish what shipped or which operations the web service allows.

## Files inside each image

Paths below are relative to `/app`, including in CLI where the shell starts
in `/data`.

| Images | Files | Scope |
|---|---|---|
| All | `LICENSE`, `THIRD_PARTY_NOTICES/`, `os-inventory.txt`, `library-inventory.txt` | DVBFixer, base OS packages and separately extracted Bookworm libraries for Open Babel, including X11 dependencies |
| Full and CLI | `cpu-linux-64.lock`, `wheel-inventory.txt` | Explicit Linux-64 conda environment plus additional Python wheels |
| Demo only | `python-inventory.txt` | Smaller wheel-based Python runtime |
| Full and Demo | `node-inventory.json`, `NODE-LICENSE`, `GUI-LICENSE`, `client-notices.tar.gz` | Node runtime dependencies and web notices; the archive also includes build dependency notices |

Inspect installed package licenses and `/usr/share/doc` too. CLI omits Node
and the GUI. Use absolute paths and override the entrypoint for inspection:

```sh
docker run --rm --platform linux/amd64 --pull=never --network none --entrypoint cat \
  dvbfixer:oneq-full /app/cpu-linux-64.lock /app/wheel-inventory.txt \
  /app/os-inventory.txt /app/library-inventory.txt /app/node-inventory.json
docker run --rm --platform linux/amd64 --pull=never --network none --entrypoint cat \
  dvbfixer:oneq-cli /app/cpu-linux-64.lock /app/wheel-inventory.txt \
  /app/os-inventory.txt /app/library-inventory.txt
docker run --rm --platform linux/amd64 --pull=never --network none --entrypoint cat \
  dvbfixer:oneq-demo /app/python-inventory.txt /app/os-inventory.txt \
  /app/library-inventory.txt /app/node-inventory.json
```

## CPU environments

The lock records installation inputs. The Full and CLI runtime omits conda
package test fixtures, compiled Python caches, static archives, selected
development headers, build metadata and manual pages. It retains the certificate
store, package notices and scientific data. The build separates Python, MKL,
other native libraries and the rest of the prefix for export. They are restored
under the original `/opt/cpu` paths. Use a development environment for compiling
extensions.

**Full and CLI** use the [explicit lock](cpu-linux-64.lock) with SHA-256
package digests, Python 3.12, NumPy 1.26, Biopython 1.85 and OpenFF Toolkit
Base 0.18.1 with matching constraints and XML dependencies. Micromamba links
the environment on the native builder. The two skipped post-link scripts
provide MPI guidance and MODELLER license setup. CPU OpenMM and Open Babel
come from wheels. The image includes AmberTools, Probe, MSA engines, PySCF,
MODELLER and three [Top bundles](DEPLOYMENT.md#5-force-fields-in-the-full-image).

**Demo** uses Python 3.12, NumPy 2.2.6, SciPy 1.15.3, Biopython 1.85,
OpenMM 8.4.0, PDBFixer 1.12.0, PROPKA, Gemmi, Open Babel, RDKit, Pillow,
MDAnalysis, Plotly and Amber19SB. It omits AmberTools, GAFF2, Probe,
MODELLER and MSA executables. See [Demo tools](README.md#demo-tools).

All three target CPU execution. The builds remove OpenMM OpenCL plugins
and omit GPU runtimes, diffusion weights, external GROMACS and PSI4.

## Licensing and secrets

Before building Full or CLI confirm permission to install and host MODELLER
10.8 for **all** service or terminal users, including when evaluating without
a key. A valid key does not grant redistribution rights. Review bundled
binaries, force fields, transitive licenses, GPL and corresponding-source
obligations (especially Open Babel and MDAnalysis) before distribution.
Retain required sources and notices. [OpenMM-Licenses.txt](OpenMM-Licenses.txt)
comes from OpenMM commit `47684368dbbe4185d068be77d32a962059cfc37c`,
`docs-source/licenses/Licenses.txt`.

Inject optional `KEY_MODELLER` only through OneQ runtime secrets. Keep it
out of source, build context, build arguments, env files, URLs and logs.
The [launcher](cpu-start.py) validates with suppressed output and stores
an accepted key in a mode-0600 file in a private mode-0700 directory under
`/tmp`. Full removes the variable before starting Node. Missing or rejected
keys disable licensed web operations. [CLI](CLI.md) validates per invocation;
terminal users can still access the original runtime environment. Protect
the container configuration and scratch volume. Replace the Pod and discard
scratch on rotation.
