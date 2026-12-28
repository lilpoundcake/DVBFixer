"""Initialize a private runtime-only MODELLER key before starting Node."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def configure():
    key = os.environ.pop("KEY_MODELLER", "").strip()
    os.environ.pop("DVBFIXER_MODELLER_FILE", None)
    if os.environ.get("DVBFIXER_SERVER_PROFILE") != "oneq-full":
        raise SystemExit("Full CPU image requires DVBFIXER_SERVER_PROFILE=oneq-full")
    if not key or len(key) > 256 or not key.isascii() or not key.isprintable():
        return False
    directory = Path(tempfile.mkdtemp(prefix="oneq-", dir="/tmp"))
    secret = directory / "license"
    with open(
        secret, "x", opener=lambda path, flags: os.open(path, flags, 0o600)
    ) as stream:
        stream.write(key)
    try:
        result = subprocess.run(
            [sys.executable, "-I", "-c", "import modeller; modeller.Environ()"],
            env={"PATH": os.environ["PATH"], "HOME": "/tmp", "DVBFIXER_MODELLER_FILE": str(secret)},
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=15, cwd=directory,
        )
        if result.returncode == 0:
            os.environ["DVBFIXER_MODELLER_FILE"] = str(secret)
            return True
    except subprocess.TimeoutExpired:
        pass
    secret.unlink()
    directory.rmdir()
    return False


if __name__ == "__main__":
    print("MODELLER enabled" if configure() else "MODELLER unavailable", flush=True)
    os.execv("/usr/local/bin/node", ["node", "/app/dist-server/server.js"])
