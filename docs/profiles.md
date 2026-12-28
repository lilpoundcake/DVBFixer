# Choose a DVBFixer profile

[User guide](README.md) · [Local installation](installation.md) · [OneQ containers](../deploy/oneq/README.md)

## Where will you work?

| Choice | Interface | Storage | Start here |
|---|---|---|---|
| Standard | Local scientific CLI | Your filesystem | [Install](installation.md) |
| Desktop | Standard plus a local browser GUI | Local workspace directory | [Launch Desktop](commands/gui.md) |
| OneQ Full | Hosted CPU web application | Temporary by default; dedicated `/data` volume for persistence | [Full deployment](../deploy/oneq/DEPLOYMENT.md) |
| OneQ Demo | Hosted web application with a smaller tool set | Temporary `/tmp/dvbfixer` only | [Demo setup](../deploy/oneq/README.md) |
| OneQ CLI | Full CPU environment, terminal or single command | Mount writable `/data` to keep files | [Terminal guide](../deploy/oneq/CLI.md) |

Standard and Desktop are installer choices. Optional diffusion backends use
separate local runtimes. OneQ images contain no GPU runtime or diffusion weights.
OneQ CLI has no web server or workspace authorization. Restrict shell access
to trusted users and review [image contents and terms](../deploy/oneq/INVENTORY.md).

## OneQ build and runtime

Select `PROFILE` at image build time. Keep the matching server configuration
when deploying a web image. Check `/api/health` after deployment for the active
profile and `temporaryStorage` flag. Download temporary results before replacement.

| Docker `PROFILE` | `DVBFIXER_SERVER_PROFILE` | `DVBFIXER_GUI_DATA_DIR` | Authentication |
|---|---|---|---|
| `full` (default) | `oneq-full` | `/tmp/dvbfixer` | Bearer |
| `full` | `oneq-full` | `/data` | Bearer or password accounts |
| `demo` | `oneq-demo` | `/tmp/dvbfixer` | Bearer |
| `cli` | Unused | Unused | Platform terminal access |

Mounting a volume alone leaves Full in temporary mode. Set the data directory
explicitly and verify persistence before admitting users. Temporary web sessions
allow up to 1 MiB per upload and 16 MiB per workspace. Persistent Full defaults
to 100 MiB and 5 GiB respectively; deployment settings can change these limits.
Switching storage modes does not migrate files.

## Web capabilities

| Capability | Desktop | Demo | Full |
|---|---|---|---|
| Command forms | Local tool set | Restricted | CPU tools subject to server policy |
| Homology workspace | Yes | No | Alignment and fitting; modeling requires validated MODELLER |
| Diffusion | With separately configured runtime | No | No |
| Account administration | No | No | Persistent password mode only |
| `GET /api/v1/openapi.json` | Available | Unavailable | Unavailable |

For web applications, inspect the authenticated `/api/dvbfixer-spec` for the
commands offered by that server. See [API scope](api.md) and [account management](administration/README.md).
The [Ubuntu/systemd guide](deployment.md) covers a separate standalone server
deployment with its own host acceptance checks.
