"""Private seeds 17/29: capture real native consumers, never replace coordinates."""
from __future__ import annotations

import hashlib
import json
import os
import runpy
import socket
from dataclasses import fields
from pathlib import Path

import numpy as np
import torch
from rfd3.model.inference_sampler import SampleDiffusionConfig
from rfd3.model.RFD3 import RFD3
from rfd3.trainer.rfd3 import AADesignTrainer

ROOT = Path(os.environ['DVBFIXER_RFD3_TRANSPORT_OUTPUT'])
ROOT.mkdir(exist_ok=False)
MANIFEST = json.loads(Path(os.environ['DVBFIXER_RFD3_FULL_MANIFEST']).read_text())
ASSEMBLE = AADesignTrainer._assemble_network_inputs
FORWARD = RFD3.forward
STATE = {}


def save(name, data):
    with (ROOT/name).open('x') as stream:
        json.dump(data, stream, indent=2, allow_nan=False)


def array(tensor):
    return tensor.detach().cpu().numpy().copy()


def capture(self, example):
    if STATE:
        raise ValueError('one declared example only')
    atoms = example['atom_array']
    arrays = {k: np.asarray(atoms.get_annotation(k)).copy() for k in atoms.get_annotation_categories()}
    arrays['coord'] = atoms.coord.copy()
    arrays['bonds'] = atoms.bonds.as_array().copy()
    np.savez_compressed(ROOT/'native-example.npz', **arrays)
    expected = {(r['atom']['chain']+r['atom']['residue_number'], r['atom']['atom_name']): r for r in MANIFEST['axis']}
    keys = list(zip(map(str,atoms.src_component), map(str,atoms.gt_atom_name)))
    if len(set(keys)) != len(keys) or set(keys) != set(expected):
        raise ValueError('native chemical identity axis changed')
    for i,key in enumerate(keys):
        row = expected[key]
        if (str(atoms.res_name[i]) != row['residue_name']
                or bool(atoms.is_motif_atom_with_fixed_coord[i]) != row['fixed']
                or not bool(atoms.is_motif_atom_with_fixed_seq[i])):
            raise ValueError('native sequence or ownership changed')
    # Verify every physical peptide edge, not just the selected boundaries.
    bonds = {frozenset((int(i),int(j))) for i,j,_ in arrays['bonds']}
    lookup = {key:i for i,key in enumerate(keys)}
    residues = list(dict.fromkeys(r['atom']['chain']+r['atom']['residue_number'] for r in MANIFEST['axis']))
    for first,second in zip(residues,residues[1:]):
        if first[0] == second[0] and frozenset((lookup[first,'C'],lookup[second,'N'])) not in bonds:
            raise ValueError('native topology lost a physical peptide edge')
    STATE.update(example=arrays)
    return ASSEMBLE(self,example)


def traced(self, input, coord_atom_lvl_to_be_noised=None, *args, **kwargs):
    if not STATE or STATE.get('called') or self.training:
        raise ValueError('unexpected native model route')
    STATE['called'] = True
    features = input['f']
    arrays = {k:array(features[k]) for k in ('is_motif_atom_with_fixed_coord','is_motif_atom_with_fixed_seq','atom_to_token_map')}
    arrays['reference_coords'] = array(coord_atom_lvl_to_be_noised)
    for key in ('is_motif_atom_with_fixed_coord','is_motif_atom_with_fixed_seq'):
        if not np.array_equal(arrays[key],STATE['example'][key]):
            raise ValueError('actual model masks differ from checked native example')
    sampler = self.inference_sampler.sampler
    save('effective-model.json', {'f_pred':self.diffusion_module.f_pred,
         'sampler':{f.name:getattr(sampler,f.name) for f in fields(SampleDiffusionConfig)},
         'device':str(coord_atom_lvl_to_be_noised.device), 'reference_dtype':str(coord_atom_lvl_to_be_noised.dtype)})
    if (self.diffusion_module.f_pred != 'edm' or sampler.allow_realignment
            or sampler.num_timesteps != 200 or sampler.n_recycle != 2
            or coord_atom_lvl_to_be_noised.device.type != 'mps'):
        raise ValueError('effective model route/configuration differs from declaration')
    seed = int(os.environ['DVBFIXER_RFD3_MODEL_SEED'])
    expected_seeds = STATE.get('declared_seeds', (17,29))
    if seed not in expected_seeds:
        raise ValueError('only the two prospective panel seeds are declared')
    before = hashlib.sha256(array(torch.mps.get_rng_state()).tobytes()).hexdigest()
    torch.mps.manual_seed(seed)
    save('seed-amendment.json', {'method':'private-mps-seed-at-model-v1', 'seed':seed,
         'before_sha256':before, 'after_sha256':hashlib.sha256(array(torch.mps.get_rng_state()).tobytes()).hexdigest()})
    calls = 0

    def noisy(module, arguments, kw):
        nonlocal calls
        calls += 1
        if calls == 1:
            arrays['first_noisy'] = array(kw['X_noisy_L'])
            np.savez_compressed(ROOT/'first-noisy.npz', **arrays)
        arrays['last_noisy'] = array(kw['X_noisy_L'])

    handle = self.diffusion_module.register_forward_pre_hook(noisy,with_kwargs=True)
    try:
        np.savez_compressed(ROOT/'native-forward-input.npz', **arrays)
        result = FORWARD(self,input,coord_atom_lvl_to_be_noised,*args,**kwargs)
        arrays['final_X_L'] = array(result['X_L'])
        return result
    finally:
        handle.remove()
        np.savez_compressed(ROOT/'native-transport.npz', **arrays)
        save('consumer.json', {'diffusion_module_calls':calls, 'final_return_captured':'final_X_L' in arrays,
             'private_observation_reinjection_or_frame_changes':False, 'coordinates_copied_without_decimal_serialization':True})


def forbidden(*args,**kwargs):
    raise RuntimeError('panel inference forbids network access')


if __name__ == '__main__':
    socket.create_connection = socket.socket.connect = socket.socket.connect_ex = forbidden
    AADesignTrainer._assemble_network_inputs = capture
    RFD3.forward = traced
    runpy.run_module('rfd3.cli',run_name='__main__')
