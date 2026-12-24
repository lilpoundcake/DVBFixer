"""Private internal-gap sample: preserve source SG edges, retain stock token features."""
import json
import os
import runpy
import socket
from pathlib import Path

import numpy as np
from biotite.structure import BondType
from rfd3.inference.input_parsing import DesignInputSpecification
from scripts import trace_free_gap_cohort as trace
from scripts.check_internal_disulfide_transport import link_indices

from dvbfixer.model.diffusion.contract import DiffusionRequest

REQUEST = DiffusionRequest.from_json(Path(trace.MANIFEST['request_path']).read_text())
PREPARE = DesignInputSpecification.to_pipeline_input


def prepare(self, *args, **kwargs):
    data = PREPARE(self, *args, **kwargs)
    atoms = data['atom_array']
    for i, j in link_indices(atoms, REQUEST):
        atoms.bonds.add_bond(i, j, BondType.SINGLE)
    return data


def capture(self, example):
    atoms = example['atom_array']
    pairs = link_indices(atoms, REQUEST)
    graph = {tuple(sorted((int(i), int(j)))) for i, j, _ in atoms.bonds.as_array()}
    if not set(pairs) <= graph:
        raise ValueError('source disulfides missing at actual consumer')
    return trace.capture(self, example)


def forward(self, input, *args, **kwargs):
    token = trace.array(input['f']['token_bonds'])
    if token.shape[-2:] != (412, 412) or np.any(token):
        raise ValueError('unexpected stock polymer token-bond features')
    trace.save('link-consumer.json', {'explicit_graph_pairs': 18, 'nonzero_token_bonds': 0,
                                     'seed': int(os.environ['DVBFIXER_RFD3_MODEL_SEED'])})
    return trace.traced(self, input, *args, **kwargs)


if __name__ == '__main__':
    socket.create_connection = socket.socket.connect = socket.socket.connect_ex = trace.forbidden
    DesignInputSpecification.to_pipeline_input = prepare
    trace.AADesignTrainer._assemble_network_inputs = capture
    trace.RFD3.forward = forward
    runpy.run_module('rfd3.cli', run_name='__main__')
