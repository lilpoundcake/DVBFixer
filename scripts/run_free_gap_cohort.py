"""Execute only the two admitted 1FR2 seeds, serially with the original ML lock."""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

from scripts.mac_reconstruction_comparison import digest, save
from scripts.retained_evidence import freeze_code, verify_bindings


def run(project, cohort):
    code = Path(__file__).resolve().parents[1]
    runtime = project/'.artifacts/mac-reconstruction-2026-11-11'
    checkpoint = runtime/'assets/rfd3.ckpt'
    if digest(checkpoint) != '9b3f85923e0d51e9453e15cdd2f8c666e7ce096a60577f57d11bbc54ae6d67c1':
        raise ValueError('checkpoint differs from declaration')
    engine = runtime/'engines/rfd3'
    if subprocess.check_output(['git','rev-parse','HEAD'],cwd=engine,text=True).strip() != '7a9c246fbf140a743d14a35248f5039e7723a23a':
        raise ValueError('engine HEAD changed')
    admissions = json.loads((cohort/'source-admission-summary.json').read_text())
    if [k for k,v in admissions.items() if v['status'] == 'admitted'] != ['1FR2']:
        raise ValueError('admitted panel changed')
    root = cohort/'1FR2'
    files = [root/p for p in ('source.pdb','request.json','admission.json','rfd3/conditioning.pdb','rfd3/input.json','rfd3/manifest.json')]
    files += [code/p for p in ('scripts/run_free_gap_cohort.py','scripts/trace_free_gap_cohort.py',
              'scripts/prepare_free_gap_cohort.py','scripts/run_mac_reconstruction_guarded.py')]
    files += [engine/'models/rfd3/src/rfd3/utils/inference.py']
    bindings = {str(p):digest(p) for p in files}
    plan = root/'execution-plan.json'
    save(plan, {'source_code_and_input_sha256':bindings, 'seeds':[17,29], 'max_calls':2,
         'checkpoint_sha256':digest(checkpoint), 'engine_head':'7a9c246fbf140a743d14a35248f5039e7723a23a',
         'schedule':'200 configured timesteps, two recycles; actual denoiser calls measured separately',
         'model_seconds_per_call':600,'RSS_GiB_max':8,'MPS_driver_GiB_max':6,
         'memory_limit_note':'existing guard is conservatively stricter than declared 8 GiB upper ceiling',
         'shared_lock':str(runtime/'ml.lock'),'automatic_retries':False,'new_backend_search':False,
         'heldout_coordinates_consumed':False,'seed_contract':'private-mps-seed-at-model-v1'})
    freeze_code(plan)
    (root/'engine-source.diff').write_bytes(subprocess.check_output(['git','diff'],cwd=engine))
    results = []
    for seed in (17,29):
        verify_bindings(bindings)
        work = root/f'seed-{seed}'
        work.mkdir()
        command = [sys.executable,str(code/'scripts/run_mac_reconstruction_guarded.py'),
             '--python',str(runtime/'envs/rfd3/bin/python'),'--module','trace_free_gap_cohort',
             '--output',str(work/'execution'),'--timeout','600','--resource-policy','pressure-v2','--',
             'design',f'inputs={root / "rfd3/input.json"}',f'out_dir={work / "predictions"}',
             f'ckpt_path={checkpoint}',f'seed={seed}','diffusion_batch_size=1','n_batches=1','inference_mode=fast',
             'compile_model=false','compile_cuda_graphs=false','inference_kernel_backend=torch',
             'inference_num_workers=0','prevalidate_inputs=true','skip_existing=false',
             'inference_sampler.num_timesteps=200','inference_sampler.n_recycle=2','low_memory_mode=false']
        save(work/'command.json',command)
        env = {**os.environ,'PYTHONPATH':os.pathsep.join(map(str,(code,code/'src',code/'scripts'))),
             'DVBFIXER_RFD3_TRANSPORT_OUTPUT':str(work/'transport'),
             'DVBFIXER_RFD3_FULL_MANIFEST':str(root/'rfd3/manifest.json'),'DVBFIXER_RFD3_MODEL_SEED':str(seed)}
        status = subprocess.run(command,cwd=project,env=env).returncode
        row = {'seed':seed,'guard_returncode':status,'scientific_acceptance':False,'retry_executed':False}
        if (work/'execution/execution.json').is_file():
            row['execution'] = json.loads((work/'execution/execution.json').read_text())
        results.append(row)
        save(work/'technical-result.json',row)
        if status or 'execution' not in row or row['execution']['guard_stop_reason'] is not None:
            # A broken/failed resource guard is not permission to spend the
            # remaining seeds. Its reliability is a separate continuation gate.
            break
    verify_bindings(bindings)
    save(root/'execution-summary.json',results)
    return results


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project',type=Path,required=True)
    parser.add_argument('--cohort',type=Path,required=True)
    args = parser.parse_args()
    print(json.dumps(run(args.project.resolve(),args.cohort.resolve())))
