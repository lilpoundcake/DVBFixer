"""One authorized declared panel seed; no automatic continuation or retry."""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

from scripts.mac_reconstruction_comparison import digest, save
from scripts.retained_evidence import freeze_code


def run(project, *, seed=17):
    if seed not in (17,29):
        raise ValueError('only the declared panel seeds are permitted')
    code = Path(__file__).resolve().parents[1]
    base = project/'tmp/free-diffusion-gap-cohort-2026-11-30'
    old = base/'attempt01/1FR2'
    plan = json.loads((old/'execution-plan.json').read_text())
    for name,expected in plan['source_code_and_input_sha256'].items():
        path = Path(name)
        if path.is_relative_to(old) and digest(path) != expected:
            raise ValueError('frozen conditioning/request changed')
    checkpoint = project/'.artifacts/mac-reconstruction-2026-11-11/assets/rfd3.ckpt'
    if digest(checkpoint) != plan['checkpoint_sha256']:
        raise ValueError('checkpoint changed')
    output = base/f'attempt02/1FR2/seed-{seed}'
    output.mkdir(parents=True,exist_ok=False)
    command = json.loads((old/'seed-17/command.json').read_text())
    command[1] = str(code/'scripts/guard_free_gap_retry.py')
    command[command.index('--output')+1] = str(output/'execution')
    command = [f'out_dir={output / "predictions"}' if a.startswith('out_dir=') else
               f'seed={seed}' if a.startswith('seed=') else a for a in command]
    files = [code/'scripts'/name for name in ('retry_free_gap_cohort.py','guard_free_gap_retry.py',
             'free_gap_watchdog.py','run_mac_reconstruction_guarded.py','trace_free_gap_cohort.py')]
    files += [old/name for name in ('source.pdb','request.json','rfd3/input.json','rfd3/conditioning.pdb','rfd3/manifest.json')]
    save(output/'plan.json',{'source_code_and_input_sha256':{str(p):digest(p) for p in files},
         'authorization':'explicit user authorization: seed17 retry or declared seed29 continuation',
         'previous_attempt':str(old/'seed-17') if seed == 17 else None,
         'seed':seed,'maximum_new_model_children':1,
         'same_conditioning_and_checkpoint':True,'checkpoint_sha256':digest(checkpoint),
         'timeout_seconds':600,'MPS_driver_GiB_max':6,'RSS_GiB_max':8,
         'watchdog_controls':'timeout and guard-disappearance controls passed without ML',
         'automatic_retries':False,'other_seeds_started':False})
    freeze_code(output/'plan.json')
    save(output/'command.json',command)
    env = {**os.environ,'PYTHONPATH':os.pathsep.join(map(str,(code,code/'src',code/'scripts'))),
         'DVBFIXER_RFD3_TRANSPORT_OUTPUT':str(output/'transport'),
         'DVBFIXER_RFD3_FULL_MANIFEST':str(old/'rfd3/manifest.json'),
         'DVBFIXER_RFD3_MODEL_SEED':str(seed),'DVBFIXER_FREE_GAP_TIMEOUT_SECONDS':'600'}
    status = subprocess.run(command,cwd=project,env=env).returncode
    result = {'guard_returncode':status,'seed':seed,'scientific_acceptance':False,'automatic_retry':False}
    if (output/'execution/execution.json').is_file():
        result['execution'] = json.loads((output/'execution/execution.json').read_text())
    save(output/'technical-result.json',result)
    print(json.dumps(result),flush=True)


if __name__ == '__main__':
    run(Path(sys.argv[1]).resolve(), seed=int(sys.argv[2]) if len(sys.argv)>2 else 17)
