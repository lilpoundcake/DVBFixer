"""Explicit full-pair Mac memory arm; no skipped native initializer operations."""
import importlib.util
import json
import runpy
from pathlib import Path

import torch
from rfd3.model.layers.blocks import PositionPairDistEmbedder, SinusoidalDistEmbed
from rfd3.model.layers.encoders import TokenInitializer

ROOT = Path(__file__).resolve().parent


def load(name):
    spec = importlib.util.spec_from_file_location(name, Path("deploy/rfd3") / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


BASIC, EXTENDED = load("mps_pairwise"), load("mps_pairwise_extended")
SINUSOIDAL = SinusoidalDistEmbed.forward
REFERENCE = PositionPairDistEmbedder.forward
INITIALIZE = TokenInitializer.forward
CALLS = []


def trim():
    # Release unused allocator cache, not live tensors or watermarks. No RNG,
    # weights, values, masks, attention neighbourhoods or scientific gates change.
    torch.mps.synchronize()
    torch.mps.empty_cache()


def run_operator(name, function, values):
    trim()
    row = {"operation": name, "input_shape": list(values.shape), "rows": 64,
           "completed": False, "live_before": torch.mps.current_allocated_memory(),
           "driver_before": torch.mps.driver_allocated_memory()}
    CALLS.append(row)
    (ROOT / "memory-hook-progress.json").write_text(json.dumps(CALLS, indent=2) + "\n")
    result = function()
    trim()
    row.update(completed=True, output_shape=list(result.shape),
               live_after=torch.mps.current_allocated_memory(), driver_after=torch.mps.driver_allocated_memory())
    (ROOT / "memory-hook-progress.json").write_text(json.dumps(CALLS, indent=2) + "\n")
    return result


def sine(self, positions, valid_mask):
    if positions.device.type != "mps" or positions.ndim != 2 or positions.shape[-2] < 64 or self.c_atompair != 16:
        return SINUSOIDAL(self, positions, valid_mask)
    return run_operator("sinusoidal-all-pairs", lambda: BASIC.sinusoidal_rows(self, positions, valid_mask), positions)


def reference(self, positions, valid_mask):
    if (positions.device.type != "mps" or positions.ndim != 2 or positions.shape[-2] < 64
            or self.embed_frame or self.process_inverse_dist.out_features != 16):
        return REFERENCE(self, positions, valid_mask)
    return run_operator("reference-all-pairs", lambda: EXTENDED.reference_rows(self, positions, valid_mask), positions)


def bind_pointwise(module, name):
    original = module.forward

    def pointwise(values):
        if values.device.type != "mps" or values.ndim != 3 or values.shape[0] < 64:
            return original(values)
        return run_operator(name, lambda: EXTENDED.pointwise_rows(original, values, training=module.training), values)

    module.forward = pointwise


def initialize(self, features):
    if features["atom_to_token_map"].device.type == "mps" and len(features["atom_to_token_map"]) >= 64:
        if self.use_chunked_pll:
            raise RuntimeError("approximate/native low_memory_mode is not this memory arm")
        if not getattr(self, "_private_pair_rows_installed", False):
            if (not isinstance(self.pair_mlp, torch.nn.Sequential)
                    or len(self.pair_mlp) != 6 or any(not isinstance(layer, (torch.nn.ReLU, torch.nn.Linear)) for layer in self.pair_mlp)
                    or sum(isinstance(layer, torch.nn.Linear) for layer in self.pair_mlp) != 3
                    or not isinstance(self.process_pll, torch.nn.Linear)):
                raise RuntimeError("native pointwise layer structure changed")
            before = tuple(self.state_dict())
            bind_pointwise(self.pair_mlp, "all-three-pair-MLP-layers")
            bind_pointwise(self.process_pll, "pointwise-projection-before-unchanged-pooling")
            if tuple(self.state_dict()) != before:
                raise RuntimeError("memory wrapper altered native parameter keys")
            self._private_pair_rows_installed = True
    return INITIALIZE(self, features)


if __name__ == "__main__":
    SinusoidalDistEmbed.forward = sine
    PositionPairDistEmbedder.forward = reference
    TokenInitializer.forward = initialize
    runpy.run_path(str(ROOT / "trace_native.py"), run_name="__main__")
