"""Exercise watchdog termination without loading Torch or running science."""
import json
import subprocess
import sys
from pathlib import Path

WATCHDOG = Path(__file__).resolve().parents[1]/'scripts/free_gap_watchdog.py'


def test_independent_timeout_stops_owned_child(tmp_path):
    code = ('import runpy,time;from pathlib import Path;'
            f'w=runpy.run_path({str(WATCHDOG)!r});w["start"](Path({str(tmp_path)!r}),.3);time.sleep(30)')
    child = subprocess.Popen([sys.executable,'-c',code],start_new_session=True)
    try:
        assert child.wait(timeout=10) != 0
        report = json.loads((tmp_path/'independent-watchdog-stop.json').read_text())
        assert report['reason'] == 'independent-wall-time-limit'
        assert report['scientific_child_pid'] == child.pid
    finally:
        if child.poll() is None:
            child.kill()
            child.wait(timeout=5)


def test_independent_guard_loss_stops_owned_child(tmp_path):
    code = ('import runpy,time;from pathlib import Path;'
            f'w=runpy.run_path({str(WATCHDOG)!r});w["start"](Path({str(tmp_path)!r}),30);'
            f'Path({str(tmp_path / "ready")!r}).write_text("ready");time.sleep(30)')
    parent_code = ('import subprocess,sys,time;from pathlib import Path;'
                  f'p=subprocess.Popen([sys.executable,"-c",{code!r}],start_new_session=True);'
                  f'Path({str(tmp_path / "pid")!r}).write_text(str(p.pid));'
                  f'\nwhile not Path({str(tmp_path / "ready")!r}).exists():time.sleep(.01)')
    subprocess.run([sys.executable,'-c',parent_code],check=True,timeout=10)
    import time

    import psutil

    pid = int((tmp_path/'pid').read_text())
    deadline = time.monotonic()+10
    while time.monotonic() < deadline:
        try:
            if psutil.Process(pid).status() == psutil.STATUS_ZOMBIE:
                break
        except psutil.NoSuchProcess:
            break
        time.sleep(.05)
    else:
        psutil.Process(pid).kill()
        raise AssertionError('owned child survived guard disappearance')
    report = json.loads((tmp_path/'independent-watchdog-stop.json').read_text())
    assert report['reason'] == 'parent-guard-disappeared'
