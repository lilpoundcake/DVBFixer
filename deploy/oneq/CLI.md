# OneQ terminal and one-shot CLI

Choose `PROFILE=cli` in the [OneQ build](README.md). Leave the startup
command empty for a long-lived terminal. Disable HTTP ingress and HTTP
probes. Open a terminal and run `dvbfixer --help`. For a single job, pass
the subcommand and arguments directly to the image entrypoint; the container
returns the CLI exit status.

There is no web server, workspace ACL, application quota or HTTP authentication.
Restrict shell and exec access to trusted users. Everyone with terminal
access can read the container's files and runtime secrets. Separate users
with different access rights into separate deployments and volumes.

## Storage and secrets

- Run as `10001:10001` with a read-only root, private bounded writable `/tmp`
  and a dedicated writable volume at `/data` (the working directory).
  Check access and persistence yourself. Without a mount, container-local
  files can disappear on replacement. Set CPU, memory, PID and disk limits
  in OneQ.
- Mount only selected inputs read-only. Keep the checkout, home directory,
  secrets, Docker socket, Desktop data and web service PVC outside the
  container. Copy approved exports into independent storage for CLI use.
- Apply [Full/CLI licensing](INVENTORY.md#licensing-and-secrets). If authorized,
  inject `KEY_MODELLER` via a runtime secret. Each top-level `dvbfixer`
  invocation validates a supplied key and cleans up its temporary license
  file on normal exit. Replace the Pod and discard scratch on rotation.

If MODELLER reports `Invalid license key: XXXX`, check the terminal without
printing the secret:

```sh
command -v dvbfixer
test -r /opt/cpu/libexec/dvbfixer/cpu-start.py && echo "License helper present"
test -n "${KEY_MODELLER:-}" && echo "Secret present" || echo "Secret missing"
dvbfixer doctor
```

Check the `Modeller` line. In Full, a terminal starts independently of the
web server and needs its own `KEY_MODELLER` environment variable. Full through
0.13.2 and CLI before 0.13.1 could skip initialization when a shell selected
`/opt/cpu/bin/dvbfixer`. On those images use `/app/dvbfixer`
if present. Rebuild and replace the container if that path is missing.
The CLI entrypoint and license helper now live under `/opt/cpu`. Keep mounts
at `/data` so the inventories in `/app` remain accessible. If the variable
is missing, check runtime secret injection into the terminal and replace
the Pod. Never print the key or put it in a command argument.

## Local check

Run from the repository root. The example gives the container one read-only
fixture and creates a fresh named volume for outputs. Keep the same shell
for the host commands.

```sh
docker build --platform linux/amd64 --build-arg PROFILE=cli \
  -f deploy/oneq/Dockerfile -t dvbfixer:oneq-cli .
python3 deploy/oneq/cli-smoke.py dvbfixer:oneq-cli

data=$(docker volume create)
input="$PWD/tests/fixtures/protein_context/1UBQ.pdb"
docker run -d --name oneq-cli --network none --read-only \
  --tmpfs /tmp:rw,nosuid,size=256m,mode=1777 \
  --mount "type=volume,src=$data,dst=/data" \
  --mount "type=bind,src=$input,dst=/input.pdb,readonly" dvbfixer:oneq-cli
docker exec -it oneq-cli sh
```

In the container:

```sh
id
pwd
dvbfixer --help
dvbfixer diagnose /input.pdb --format json -o /data/report.json
exit
```

Back on the host, verify the report, stop the terminal and try one-shot use:

```sh
docker cp oneq-cli:/data/report.json ./oneq-cli-report.json
docker stop oneq-cli
docker rm oneq-cli
docker run --rm --network none --read-only \
  --tmpfs /tmp:rw,nosuid,size=256m,mode=1777 \
  --mount "type=volume,src=$data,dst=/data" \
  --mount "type=bind,src=$input,dst=/input.pdb,readonly" \
  dvbfixer:oneq-cli diagnose /input.pdb --format json
```

Diagnose can return 1 for findings; inspect the report and exit status.
Keep the volume until outputs are verified. Remove only this disposable
volume with `docker volume rm "$data"` when finished. Repeat the
[target checks](ACCEPTANCE.md#target-host) before relying on persistence.
