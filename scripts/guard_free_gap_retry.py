"""Retain the original resource guard, adding an independent child lifetime bound."""
from __future__ import annotations

import os
import sys
from pathlib import Path

import run_mac_reconstruction_guarded as guard

if __name__ == '__main__':
    watchdog = Path(__file__).with_name('free_gap_watchdog.py').resolve()
    timeout = int(os.environ['DVBFIXER_FREE_GAP_TIMEOUT_SECONDS'])
    if timeout not in (600, 1200) or sys.argv[sys.argv.index('--timeout') + 1] != str(timeout):
        raise ValueError('independent and parent guards must match the declared timeout')
    # Executed before Torch import, so the watchdog cannot share a blocked
    # inference GIL. Its independent session survives disappearance of the guard.
    prefix = f'''import runpy,sys
from pathlib import Path
_watchdog = runpy.run_path({str(watchdog)!r})
_watchdog["start"](Path(sys.argv[1]), {timeout})
'''
    guard.CHILD = prefix + guard.CHILD
    guard.main(default_mps_gib=9)
