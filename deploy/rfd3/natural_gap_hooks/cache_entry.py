"""Separate cache-boundary arm, with the existing exact full-pair tiling."""
import importlib.util
import json
import runpy
from pathlib import Path

from rfd3.model.RFD3 import RFD3

ROOT = Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location("private_mps_cache", Path("deploy/rfd3/mps_cache_boundary.py"))
CACHE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(CACHE)
ORIGINAL = RFD3.forward


def memory_forward(self, *args, **kwargs):
    if self.training:
        raise RuntimeError("private Mac memory arm is inference-only")
    selected = {"TokenInitializer", "LocalAtomTransformer", "StructureLocalAtomTransformerBlock",
                "DiffusionTokenEncoder", "PairformerBlock", "LocalTokenTransformer",
                "StructureLocalTokenTransformerBlock", "AtomDecoder"}
    handles, installed = [], []
    for name, module in self.named_modules():
        if type(module).__name__ in selected:
            handles.extend(CACHE.install_boundary(module, ROOT / "cache-boundaries.jsonl", label=name))
            installed.append({"name": name, "class": type(module).__name__})
    with (ROOT / "cache-hook-installation.json").open("x") as stream:
        json.dump(installed, stream, indent=2)
    try:
        return ORIGINAL(self, *args, **kwargs)
    finally:
        for handle in handles:
            handle.remove()


if __name__ == "__main__":
    RFD3.forward = memory_forward
    runpy.run_path(str(ROOT / "pair_entry.py"), run_name="__main__")
