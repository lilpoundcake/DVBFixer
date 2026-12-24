"""Independent private watchdog for one owned, session-leading scientific child.

Started by that child before importing Torch. It neither samples nor retries.
The original parent guard still owns RSS/MPS/pressure enforcement.
"""
from __future__ import annotations

import json
import os
import signal
import subprocess
import sys
import time
from pathlib import Path


def start(root: Path, timeout: float):
    if os.getsid(0) != os.getpid():
        raise RuntimeError('scientific child must lead its own session')
    process = subprocess.Popen([sys.executable, str(Path(__file__).resolve()),
        str(os.getpid()), str(os.getppid()), str(timeout), str(root)], start_new_session=True)
    deadline = time.monotonic()+5
    while not (root/'independent-watchdog-ready.json').is_file():
        if process.poll() is not None or time.monotonic() >= deadline:
            raise RuntimeError('independent watchdog did not establish ownership')
        time.sleep(.01)
    return process


def watch(child: int, guard: int, timeout: float, root: Path):
    mono, wall = time.monotonic(), time.time()
    if os.getppid() != child or os.getsid(child) != child:
        raise RuntimeError('watchdog cannot establish scientific child ownership')
    (root/'independent-watchdog-ready.json').write_text(json.dumps({'watchdog_pid':os.getpid(),
        'scientific_child_pid':child,'guard_pid':guard,'timeout_seconds':timeout})+'\n')
    reason = None
    while os.getppid() == child:
        try:
            os.kill(guard, 0)
        except ProcessLookupError:
            reason = 'parent-guard-disappeared'
        if max(time.monotonic()-mono, time.time()-wall) >= timeout:
            reason = 'independent-wall-time-limit'
        if reason:
            break
        time.sleep(.1)
    if reason is None:
        return  # The scientific child finished; do not touch any reused PID.
    if os.getppid() != child or os.getsid(child) != child:
        return
    report = {'reason':reason,'scientific_child_pid':child,'guard_pid':guard,
              'timeout_seconds':timeout,'elapsed_wall_seconds':time.time()-wall,
              'elapsed_monotonic_seconds':time.monotonic()-mono}
    (root/'independent-watchdog-stop.json').write_text(json.dumps(report,indent=2)+'\n')
    os.killpg(child,signal.SIGTERM)
    deadline = time.monotonic()+5
    while os.getppid() == child and time.monotonic() < deadline:
        time.sleep(.1)
    if os.getppid() == child:
        os.killpg(child,signal.SIGKILL)


if __name__ == '__main__':
    watch(int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), Path(sys.argv[4]))
