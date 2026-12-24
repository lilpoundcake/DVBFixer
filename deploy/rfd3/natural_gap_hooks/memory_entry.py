"""Private exact native gated-Transition tiling plus retained pair/cache changes."""
import importlib.util
import json
import runpy
from pathlib import Path

import torch
from rfd3.model.layers.layer_utils import Transition

ROOT = Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location("private_transition_rows", Path("deploy/rfd3/mps_pairwise_extended.py"))
HELPER = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(HELPER)
ORIGINAL = Transition.forward


def tiled(self, values):
    if values.device.type != "mps" or values.ndim not in (3, 4) or values.shape[-3] < 64:
        return ORIGINAL(self, values)
    if self.training or torch.is_grad_enabled():
        raise RuntimeError("private Transition memory path requires eval/no_grad")
    torch.mps.synchronize()
    torch.mps.empty_cache()
    result = HELPER.pointwise_rows(lambda chunk: ORIGINAL(self, chunk), values, rows=64, training=self.training)
    torch.mps.synchronize()
    torch.mps.empty_cache()
    with (ROOT / "transition-tiles.jsonl").open("a") as stream:
        stream.write(json.dumps({"input_shape": list(values.shape), "output_shape": list(result.shape),
                                 "rows": 64, "dtype": str(result.dtype),
                                 "driver_after": torch.mps.driver_allocated_memory(),
                                 "live_after": torch.mps.current_allocated_memory()}) + "\n")
    return result


if __name__ == "__main__":
    Transition.forward = tiled
    runpy.run_path(str(ROOT / "cache_entry.py"), run_name="__main__")
