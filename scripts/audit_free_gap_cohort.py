"""Independent native/readback/heldout audit of one completed declared panel seed."""
from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path

import numpy as np
from scripts.audit_free_gap_native import (
    bond_measurements,
    decode_axis,
    evaluate,
    peptide_graph_complete,
    request_names,
    save,
    sha,
)
from scripts.audit_mac_reconstruction_smoke import inventory
from scripts.free_gap_correction_policy import admission_decision
from scripts.mac_reconstruction_comparison import target_axis
from scripts.one_non_local_research import assess
from scripts.run_free_gap_correction import catastrophic_bonds, verify_source_records

from dvbfixer.model.diffusion.contract import AtomIdentity, DiffusionRequest
from dvbfixer.model.diffusion.geometry import weighted_kabsch


def audit(source, run, output):
    output.mkdir(exist_ok=False)
    request = DiffusionRequest.from_json((source/'request.json').read_text())
    if sha(source/'source.pdb') != request.normalized_pdb.sha256:
        raise ValueError('request/source digest mismatch')
    execution = json.loads((run/'execution/execution.json').read_text())
    if execution['returncode'] or execution['guard_stop_reason'] is not None:
        raise ValueError('no completed guarded model sample')
    consumer = json.loads((run/'transport/consumer.json').read_text())
    if not consumer['final_return_captured'] or consumer['diffusion_module_calls'] != 199:
        raise ValueError('native endpoint/schedule incomplete')
    expected = request_names(request)
    with np.load(run/'transport/native-example.npz',allow_pickle=False) as data:
        metadata = {k:data[k].copy() for k in data.files}
    axis = decode_axis(metadata,expected,set(request.fixed_atoms),set(request.generated_atoms))
    with np.load(run/'transport/native-transport.npz',allow_pickle=False) as data:
        final = {k:data[k].copy() for k in data.files}
    with np.load(run/'transport/native-forward-input.npz',allow_pickle=False) as data:
        for key in ('is_motif_atom_with_fixed_coord','is_motif_atom_with_fixed_seq','atom_to_token_map'):
            if not np.array_equal(data[key],final[key]):
                raise ValueError('native consumer arrays changed during sampling')
    if (final['final_X_L'].shape != (1,len(axis),3)
            or not final['is_motif_atom_with_fixed_seq'].all()
            or not np.array_equal(final['is_motif_atom_with_fixed_coord'],metadata['is_motif_atom_with_fixed_coord'])
            or not peptide_graph_complete(axis,metadata['bonds'],request)):
        raise ValueError('native masks/shape/peptide graph changed')
    points = final['final_X_L'][0].astype(float)
    bonds = bond_measurements(axis,points,metadata['bonds'],set(request.generated_atoms))
    save(output/'native-bonds.json',bonds)
    native = {a:(expected[a],str(metadata['element'][i]),points[i]) for i,a in enumerate(axis)}
    receipt = evaluate(request,source/'source.pdb',native,output)
    save(output/'native-audit.json',receipt)
    candidate = output/'source-restored.pdb'
    quality = assess(request,source/'source.pdb',candidate)
    verify_source_records((source/'source.pdb').read_text(),candidate.read_text(),request.fixed_atoms)
    broken = catastrophic_bonds(candidate.read_text(),set(request.generated_atoms))
    native_broken = [row for row in bonds if row['distance_A'] < .9 or row['distance_A'] > 2.2]
    decision = admission_decision(admission_failures=quality['request_geometry']['admission_failures'],
        catastrophic_bonds=broken or native_broken,all_l=quality['global_all_l'],
        geometry_passed=quality['validation_passed'])
    # Export resets each physical chain to ordinal 1. Map via the request's
    # established exact sequence axis; do not infer identities from a fit.
    exports = list((run/'predictions').glob('*.cif.gz'))
    if len(exports) != 1:
        raise ValueError('ambiguous/missing native export')
    exported = inventory(exports[0])
    axes = target_axis(request)
    mapped = {}
    for atom,value in exported.items():
        if atom.insertion_code:
            raise ValueError('unexpected insertion code in ordinal export')
        residue = axes[atom.chain][int(atom.residue_number)-1]
        identity = AtomIdentity(residue.chain,residue.residue_number,residue.insertion_code,atom.atom_name)
        if identity in mapped or value[0] != expected[identity]:
            raise ValueError('export chemical identity mismatch')
        mapped[identity] = value
    if set(mapped) != set(axis):
        raise ValueError('export inventory changed')
    fixed = request.fixed_atoms
    lookup = dict(zip(axis,points,strict=True))
    fit = weighted_kabsch(np.array([mapped[a][2] for a in fixed]),np.array([lookup[a] for a in fixed]))
    error = np.linalg.norm(fit.apply(np.array([mapped[a][2] for a in axis]))-points,axis=1)
    if error.max() > .002:
        raise ValueError('export exceeds original native fidelity bound')
    result = {'decision':decision,'full_geometry':quality,'source_records_byte_identical':True,
        'native_catastrophic_bonds':native_broken,'serialized_catastrophic_bonds':broken,
        'native_observed_rigid_fit_max_A':receipt['native_fixed_after_single_observed_only_fit_A']['max'],
        'export_native_rigid_fit_max_A':float(error.max()),'export_mapping':'exact request target ordinals, each physical chain',
        'execution':execution,'denoiser_calls':consumer['diffusion_module_calls'],
        'new_OpenMM_corrections':0,'scientific_qualification':False}
    # Reference scoring is deliberately last, and never an admission/ranking
    # input. Failed geometry remains retained but not published as a candidate.
    if decision == 'raw-clean-no-correction':
        truth = inventory(source/'heldout-evaluation-only.pdb')
        predicted = inventory(candidate)
        if set(truth) != set(request.generated_atoms):
            raise ValueError('heldout score cannot cover undeclared generated residues')
        scores = {}
        for label,names in (('backbone',{'N','CA','C','O'}),('CA',{'CA'}),('heavy',None)):
            atoms = [a for a in request.generated_atoms if names is None or a.atom_name in names]
            distances = np.array([np.linalg.norm(predicted[a][2]-truth[a][2]) for a in atoms])
            scores[label] = {'atom_count':len(atoms),'RMSD_A':float(np.sqrt(np.mean(distances**2))),
                             'max_A':float(distances.max())}
        result['heldout_scoring'] = {'scores':scores,'alignment':'none; original observed frame',
            'reference_read_only_after_generation_and_acceptance':True,'symmetry_matching':False}
        shutil.copyfile(candidate,output/'candidate.pdb')
        result['candidate_sha256'] = sha(output/'candidate.pdb')
    save(output/'result.json',result)
    return result


if __name__ == '__main__':
    print(json.dumps(audit(*(Path(p).resolve() for p in sys.argv[1:4])),default=str))
