"""Verify terminal, one-shot CLI and disposable volume persistence on a local amd64 image."""
import argparse
import json
import subprocess
from pathlib import Path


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
run = ["run", "--platform", "linux/amd64", "--pull=never", "--network", "none"]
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
    for flag in ("--help", "-h"):
        help_result = docker("exec", "-t", "-e", "COLUMNS=80", container, "dvbfixer", "zbs", flag)
        output = help_result.stdout + help_result.stderr
        assert "usage: dvbfixer zbs" in output
        assert "DIAGNOSTIC SUMMARY" not in output and "!!! ERROR !!!" not in output
    # A terminal may reset PATH and select the prefix launcher directly.
    fake = "invalid-smoke-key"
    for launcher in ("/app/dvbfixer", "/opt/cpu/bin/dvbfixer"):
        probe = docker("exec", "-e", f"KEY_MODELLER={fake}", container, launcher, "--version")
        assert "KEY_MODELLER was supplied but MODELLER initialization failed" in probe.stderr
        assert fake not in probe.stdout + probe.stderr
        assert probe.stdout.startswith("dvbfixer ")
    assert not docker("exec", container, "find", "/tmp", "-name", "license").stdout
    masked = docker(*run, "--rm", "--tmpfs", "/app", "-e", f"KEY_MODELLER={fake}", image, "--version")
    assert "KEY_MODELLER was supplied but MODELLER initialization failed" in masked.stderr
    assert fake not in masked.stdout + masked.stderr
    docker("exec", container, "/opt/cpu/bin/python", "-I", "-c", """
import ctypes
import ssl
from pathlib import Path
import numpy, scipy, openmm, acpype, pyscf
assert ssl.create_default_context().cert_store_stats()["x509_ca"] > 0
ctypes.CDLL("/opt/cpu/lib/libmkl_rt.so")
assert Path("/opt/cpu/share/doc/qhull/COPYING.txt").is_file()
assert Path("/opt/cpu/include/gemmi/third_party/tao/LICENSE").is_file()
assert not Path("/opt/cpu/etc/conda/test-files").exists()
""")
    docker("stop", "-t", "5", container)
    assert docker("wait", container).stdout.strip() == "0"
finally:
    docker("rm", "-f", container)

result = docker(*run, "--rm", "-v", f"{fixture}:/data/input.pdb:ro",
                image, "diagnose", "input.pdb", "--format", "json")
assert json.loads(result.stdout)["n_atoms"] == 660
volume = docker("volume", "create").stdout.strip()
try:
    docker(*run, "--rm", "-v", f"{volume}:/data", "-v", f"{fixture}:/input.pdb:ro",
           image, "diagnose", "/input.pdb", "--format", "json", "--output", "report.json")
    saved = docker(*run, "--rm", "-v", f"{volume}:/data:ro", "--entrypoint", "cat",
                   image, "/data/report.json")
    assert json.loads(saved.stdout)["n_atoms"] == 660
finally:
    docker("volume", "rm", volume)

failure = docker(*run, "--rm", image, "invalid-command", check=False)
assert failure.returncode in (1, 2)
print("OneQ CLI smoke passed")
