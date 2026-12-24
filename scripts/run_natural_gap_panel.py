"""Run the five declared yeast assemblies from deposited PDBs, serially on MPS."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import traceback

from scripts.mac_reconstruction_comparison import save
from scripts.natural_gap_input import prepare

CODE = Path(__file__).resolve().parents[1]
SCRIPTS = CODE / "scripts"
HOOKS = CODE / "deploy/rfd3"
CASES = ("1FIO", "1FUK", "1G2P", "1GPP", "1G16")


def sample(root, project, *, timeout=1200):
    runtime = project / ".artifacts/mac-reconstruction-2026-11-11"
    python = runtime / "envs/rfd3/bin/python"
    axis = json.loads((root/"axis.json").read_text())
    seed, = json.loads((root/"request.json").read_text())["seeds"]
    env = {**os.environ, "PYTHONPATH": os.pathsep.join(map(str,(root,CODE,CODE/"src",SCRIPTS,HOOKS))),
           "DVBFIXER_FREE_GAP_TIMEOUT_SECONDS": str(timeout), "DVBFIXER_RFD3_MODEL_SEED":str(seed),
           "DVBFIXER_PRIVATE_EXPECTED_ATOMS":str(len(axis)), "DVBFIXER_PRIVATE_PAIR_FINISH":"1",
           "DVBFIXER_PRIVATE_GATHER_BIAS":"1","DVBFIXER_PRIVATE_SPARSE_ROWS":"1",
           "DVBFIXER_RFD3_FULL_MANIFEST":str(root/"axis.json"),
           "DVBFIXER_RFD3_TRANSPORT_OUTPUT":str(root/"transport")}
    with (root/"preflight.log").open("xb") as log:
        subprocess.run([python,SCRIPTS/"natural_gap_transport.py","preflight",root], env=env,
                       stdout=log, stderr=subprocess.STDOUT, check=True, timeout=120)
    for name in ("pair_entry.py","memory_entry.py","cache_entry.py"):
        shutil.copyfile(HOOKS/"natural_gap_hooks"/name,root/name)
    shutil.copyfile(SCRIPTS/"natural_gap_transport.py",root/"trace_native.py")
    (root/"natural_gap_entry.py").write_text(
        f"import os,runpy\nos.chdir({str(CODE)!r})\nrunpy.run_path({str(HOOKS/'mps_accumulate_entry.py')!r},run_name='__main__')\n")
    cmd = [sys.executable,str(SCRIPTS/"guard_free_gap_retry.py"),"--python",str(python),"--module",
           "natural_gap_entry","--output",str(root/"execution"),"--timeout",str(timeout),
           "--resource-policy","pressure-v2","--","design",f"inputs={root/'input.json'}",
           f"out_dir={root/'predictions'}",f"ckpt_path={runtime/'assets/rfd3.ckpt'}",f"seed={seed}",
           "diffusion_batch_size=1","n_batches=1","inference_mode=fast","compile_model=false",
           "compile_cuda_graphs=false","inference_kernel_backend=torch","inference_num_workers=0",
           "prevalidate_inputs=true","skip_existing=false","inference_sampler.num_timesteps=200",
           "inference_sampler.n_recycle=2","low_memory_mode=false"]
    save(root/"command.json",cmd)
    subprocess.run(cmd,env=env,cwd=project,check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("project","inputs","output"):
        parser.add_argument("--"+name, type=Path, required=True)
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir(exist_ok=False)
    results = {}
    for case in CASES:
        root = output/case
        root.mkdir()
        try:
            prepare(args.inputs.resolve()/case/"source.pdb", root)
            sample(root,args.project.resolve())
            from scripts.natural_gap_decision import evaluate
            results[case] = evaluate(root)
        except Exception as exc:
            (root/"failure.log").write_text(traceback.format_exc())
            results[case] = {"status":"technical-failure","error":str(exc)}
        (output/"summary.json").write_text(json.dumps(results,indent=2)+"\n")


if __name__ == "__main__":
    main()
