"""Weightless comparison of deposited disulfides on the internal-only 1KTZ request."""
import json
import socket
import sys
from pathlib import Path

import numpy as np
import torch
from scripts.mac_reconstruction_comparison import digest, save
from scripts.preflight_retained_rfd3_full_target import check_array

from dvbfixer.model.diffusion.contract import DiffusionRequest


def link_indices(array, request):
    chemical = array.gt_atom_name if 'gt_atom_name' in array.get_annotation_categories() else array.atom_name
    axis = list(zip(map(str, array.src_component), map(str, chemical), strict=True))
    lookup = {key: i for i, key in enumerate(axis)}
    if len(lookup) != len(axis):
        raise ValueError("ambiguous native atom identities")
    pairs = []
    for link in request.retained_explicit_links:
        endpoints = []
        for atom in (link.atom1, link.atom2):
            i = lookup[(atom.chain + atom.residue_number + atom.insertion_code, atom.atom_name)]
            if (atom.atom_name != 'SG' or array.res_name[i] != 'CYS'
                    or not array.is_motif_atom_with_fixed_coord[i]):
                raise ValueError("not a fixed observed cysteine sulfur")
            endpoints.append(i)
        pairs.append(tuple(sorted(endpoints)))
    if len(pairs) != 18 or len({i for pair in pairs for i in pair}) != 36:
        raise ValueError("expected 18 unique one-partner deposited disulfides")
    return pairs


def run(root, engine, output):
    from biotite.structure import BondType
    from omegaconf import OmegaConf
    from rfd3.inference.input_parsing import DesignInputSpecification
    from rfd3.transforms.pipelines import build_atom14_base_pipeline

    manifest = json.loads((root/'manifest.json').read_text())
    rp = Path(manifest['request_path'])
    if digest(rp) != manifest['request_sha256']:
        raise ValueError("inspection request digest mismatch")
    request = DiffusionRequest.from_json(rp.read_text())
    config_dir = engine/'configs'
    config = OmegaConf.create({
        'datasets': OmegaConf.load(config_dir/'datasets/design_base.yaml'),
        'model': {'net': OmegaConf.load(config_dir/'model/components/rfd3_net.yaml')},
        'paths': {'data': {'residue_cache_dir': None}},
        'selected': OmegaConf.load(config_dir/'datasets/val/design_validation_base.yaml').dataset.transform,
    })
    kwargs = OmegaConf.to_container(config.selected, resolve=True)
    kwargs.pop('_target_')
    kwargs['diffusion_batch_size'] = 1
    spec = json.loads((root/'input.json').read_text())
    report = {}
    for arm in ('unchanged', 'source-links'):
        pipeline = build_atom14_base_pipeline(**kwargs)
        data = DesignInputSpecification(**next(iter(spec.values()))).to_pipeline_input('internal_only')
        array = data['atom_array']
        pairs = link_indices(array, request)
        if arm == 'source-links':
            for i, j in pairs:
                array.bonds.add_bond(i, j, BondType.SINGLE)
        initial = check_array(array, manifest, request)
        if arm == 'source-links' and not initial['graph_transport_passed']:
            raise ValueError("source-linked graph differs from request")
        for transform in pipeline.transforms:
            data = transform(data)
            if type(transform).__name__ == 'AggregateFeaturesLikeAF3WithoutMSA':
                break
            if type(transform).__name__ == 'BatchStructuresForDiffusionNoising':
                raise ValueError("unexpected transform order")
        else:
            raise ValueError("feature aggregation missing")
        array = data['atom_array']
        pairs = link_indices(array, request)
        graph = {tuple(sorted((int(i),int(j)))) for i,j,_ in array.bonds.as_array()}
        feats = data['feats']
        at = np.asarray(feats['atom_to_token_map'])
        token = np.asarray(feats['token_bonds'])
        token_pairs = [(at[i],at[j]) for i,j in pairs]
        encoded = [bool(token[i,j] and token[j,i]) for i,j in token_pairs]
        raw = np.asarray(array.coord)
        fixed = np.asarray(array.is_motif_atom_with_fixed_coord)
        motif = np.asarray(feats['motif_pos']).reshape(raw.shape)
        if not np.array_equal(motif[fixed], raw[fixed]) or np.any(motif[~fixed]):
            raise ValueError("observed motif coordinates or missing-coordinate mask changed")
        np.savez_compressed(output/f'{arm}.npz', bonds=array.bonds.as_array(), pairs=pairs,
                            atom_to_token=at, token_bonds=token, fixed=fixed, motif=motif)
        report[arm] = {'initial_graph':initial, 'disulfides_in_final_atom_graph':sum(p in graph for p in pairs),
                       'disulfides_in_token_bonds':sum(encoded), 'token_bonds_shape':list(token.shape),
                       'nonzero_token_bonds':int(np.count_nonzero(token)), 'fixed_motif_positions_verified':True}
    save(output/'result.json', {'arms':report,'source_default_validation_transform':True,
         'source_sha256':manifest['source_sha256'],'request_sha256':digest(rp),
         'model_calls':0,'checkpoint_loaded':False,'sampling_admitted':False})


if __name__ == '__main__':
    def forbidden(*args, **kwargs):
        raise RuntimeError("no checkpoint, neural forward or network allowed in transport preflight")

    torch.load = torch.serialization.load = torch.jit.load = forbidden
    socket.socket.connect = socket.socket.connect_ex = socket.create_connection = forbidden
    torch.nn.modules.module.register_module_forward_pre_hook(forbidden)
    run(*(Path(arg).resolve() for arg in sys.argv[1:]))
