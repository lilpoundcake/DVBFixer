"""Verify the terminal and one-shot CLI against a local amd64 image."""
import argparse
import json
from pathlib import Path
import subprocess


def docker(*args, check=True):
    return subprocess.run(
        ["docker", *args], check=check, text=True, capture_output=True, timeout=120
    )


if not __debug__:
    raise RuntimeError("Run without -O: assertions check the smoke results")

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("image", nargs="?", default="dvbfixer:oneq-cli")
image = parser.parse_args().image
fixture = Path(__file__).resolve().parents[2] / "tests/fixtures/protein_context/1UBQ.pdb"
run = ["run", "--platform", "linux/amd64", "--network", "none"]
container = docker(*run, "-d", image).stdout.strip()
try:
    docker("exec", container, "sh", "-ec", """
        test "$(id -u)" = 10001
        test "$PWD" = /data
        test -w /data
        test ! -e /app/dist-server
        if command -v node; then exit 1; fi
    """)
    assert "Usage: dvbfixer" in docker("exec", container, "dvbfixer", "--help").stdout
    docker("stop", "-t", "5", container)
    assert docker("wait", container).stdout.strip() == "0"
finally:
    docker("rm", "-f", container)

result = docker(*run, "--rm", "-v", f"{fixture}:/data/input.pdb:ro",
                image, "diagnose", "input.pdb", "--format", "json")
assert json.loads(result.stdout)["n_atoms"] == 660
failure = docker(*run, "--rm", image, "invalid-command", check=False)
assert failure.returncode in (1, 2)
print("OneQ CLI smoke passed")
