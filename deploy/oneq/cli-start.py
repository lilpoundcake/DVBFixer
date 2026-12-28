#!/opt/cpu/bin/python -I
"""Keep a terminal deployment alive or run one DVBFixer command."""
import os
from pathlib import Path
import runpy
import signal
import sys


def main():
    if sys.argv[1:] == ["--oneq-terminal"]:
        os.environ.pop("KEY_MODELLER", None)
        signal.signal(signal.SIGTERM, lambda *_: sys.exit(0))
        print("DVBFixer ready. Open a terminal and run dvbfixer --help", flush=True)
        while True:
            signal.pause()

    # Each terminal exec gets the container's original environment. Nested
    # commands inherit the validated file and leave cleanup to their parent.
    secret = None
    if "KEY_MODELLER" in os.environ and runpy.run_path("/app/cpu-start.py")["configure"]():
        secret = Path(os.environ["DVBFIXER_MODELLER_FILE"])
    try:
        from dvbfixer.cli import main as cli

        return cli()
    finally:
        if secret:
            secret.unlink(missing_ok=True)
            secret.parent.rmdir()


if __name__ == "__main__":
    sys.exit(main())
