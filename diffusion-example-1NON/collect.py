"""Collect one historical run; export native NPZ without sampling or refinement."""
import hashlib
import json
import shutil
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
OUT = Path(__file__).resolve().parent
RUN = ROOT / 'tmp/1non-local-motif-2026-11-18/attempt01'
NATIVE = RUN / 'native-0'
manifest = []


def record(name, source, operation):
    manifest.append({'file': name, 'source': str(source.relative_to(ROOT)),
                     'operation': operation,
                     'sha256': hashlib.sha256((OUT / name).read_bytes()).hexdigest()})


def copy(source, name):
    shutil.copy2(source, OUT / name)
    record(name, source, 'byte-identical copy')


copy(ROOT / 'tmp/1non-full-tetramer-diffusion-2026-11-17/attempt01/preparation/original.pdb',
     '00_original.pdb')
copy(NATIVE / 'source.pdb', '01_input.pdb')
copy(NATIVE / 'motif.pdb', '02_motif_input.pdb')
copy(RUN / 'assessment/local-motifs.pdb', '05_assembled_structure.pdb')

final_lines = (OUT / '05_assembled_structure.pdb').read_text().splitlines(keepends=True)
fragment = [line for line in final_lines if line.startswith(('ATOM  ', 'HETATM'))
            and line[21] == 'A' and 73 <= int(line[22:26]) <= 90]
assert len(fragment) == 139
(OUT / '04_inserted_fragment_A73-90.pdb').write_text(''.join(fragment) + 'TER\nEND\n')
record('04_inserted_fragment_A73-90.pdb', RUN / 'assessment/local-motifs.pdb',
       'exact atom-line extraction: chain A, residues 73-90; added TER/END')

# Native token order is the reader order with generated positions interleaved.
trace = json.loads((NATIVE / 'trace.json').read_text())
motif_residues = list(dict.fromkeys((line[21], int(line[22:26]), line[17:20])
    for line in (NATIVE / 'motif.pdb').read_text().splitlines() if line.startswith('ATOM  ')))
fixed = dict(zip(trace['fixed_positions'], motif_residues, strict=True))
names = {int(line[22:26]): line[17:20] for line in fragment}
generated_positions = [i for i in range(trace['tokens']) if i not in fixed]
assert len(generated_positions) == 18
residues = dict(fixed)
for i, number in zip(generated_positions, range(14, 32), strict=True):
    residues[i] = ('B', number, names[number + 59])
atom_order = ('N CA C CB O CG CG1 CG2 OG OG1 SG CD CD1 CD2 ND1 ND2 OD1 OD2 SD '
              'CE CE1 CE2 CE3 NE NE1 NE2 OE1 OE2 CH2 NH1 NH2 OH CZ CZ2 CZ3 NZ OXT').split()
native = np.load(NATIVE / 'native.npz', allow_pickle=False)
assert native['atom37'].shape == (114, 37, 3)
motif_lines = [line for line in (NATIVE / 'motif.pdb').read_text().splitlines()
               if line.startswith('ATOM  ')]
motif_xyz = {(line[21], int(line[22:26]), line[12:16].strip()):
             np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
             for line in motif_lines}
moving, reference = [], []
for i, (chain, number, _) in fixed.items():
    for j, atom in enumerate(atom_order):
        key = (chain, number, atom)
        if key in motif_xyz and native['atom_mask'][i, j]:
            moving.append(native['atom37'][i, j])
            reference.append(motif_xyz[key])
moving, reference = np.array(moving), np.array(reference)
u, _, vt = np.linalg.svd((moving - moving.mean(0)).T @ (reference - reference.mean(0)))
correction = np.eye(3)
correction[-1, -1] = np.linalg.det(u @ vt)
rotation = u @ correction @ vt
translation = reference.mean(0) - moving.mean(0) @ rotation
aligned = native['atom37'] @ rotation + translation
fit_error = float(np.max(np.linalg.norm(moving @ rotation + translation - reference, axis=1)))
assert fit_error < 0.00001, fit_error

# Recover original identities from the retained engine-to-source correspondence.
view = json.loads((NATIVE / 'engine-view.json').read_text())
generated_keys = {(a['chain'], a['residue_number'], a['insertion_code'])
                  for a in view['engine_view']['request']['generated_atoms']}
source_residues = list(dict.fromkeys(
    (s['chain'], int(s['residue_number']), s['insertion_code'])
    for e, s in view['engine_view']['atom_to_source']
    if (e['chain'], e['residue_number'], e['insertion_code']) not in generated_keys))
source_by_row = dict(zip(trace['fixed_positions'], source_residues, strict=True))
for i, number in zip(generated_positions, range(73, 91), strict=True):
    source_by_row[i] = ('A', number, '')
source_atoms = {(line[21], int(line[22:26]), line[26].strip(), line[12:16].strip()): line
    for line in (NATIVE / 'source.pdb').read_text().splitlines(keepends=True)
    if line.startswith('ATOM  ')}
renumbered_motif = []
for i, (chain, number, _) in fixed.items():
    sc, sn, si = source_by_row[i]
    for line in motif_lines:
        if (line[21], int(line[22:26])) != (chain, number):
            continue
        original = source_atoms[(sc, sn, si, line[12:16].strip())]
        assert line[30:54] == original[30:54]
        renumbered_motif.append(original)
(OUT / '02_motif_input.pdb').write_text(''.join(renumbered_motif) + 'TER\nEND\n')
manifest[:] = [entry for entry in manifest if entry['file'] != '02_motif_input.pdb']
record('02_motif_input.pdb', NATIVE / 'motif.pdb',
       'original source identities restored using engine-view mapping; coordinates unchanged')
lines = ['REMARK 999 DIFFUSION OUTPUT FIT TO SOURCE; SOURCE NUMBERING; REJECTED GEOMETRY\n']
serial = 0
for i in range(trace['tokens']):
    chain, number, icode = source_by_row[i]
    resname = residues[i][2]
    for j, atom in enumerate(atom_order):
        if not native['atom_mask'][i, j]:
            continue
        serial += 1
        x, y, z = aligned[i, j]
        lines.append(f'ATOM  {serial:5d} {atom:>4s} {resname:3s} {chain}{number:4d}{icode or " "}   '
                     f'{x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{0.0:6.2f}          {atom[0]:>2s}\n')
    if i + 1 == trace['tokens'] or source_by_row[i + 1][0] != chain:
        lines.append('TER\n')
lines.append('END\n')
(OUT / '03_diffusion_on_motif.pdb').write_text(''.join(lines))
record('03_diffusion_on_motif.pdb', NATIVE / 'native.npz',
       'rigid fit on 745 fixed motif atoms; source identities restored; no refinement or resampling')

details = OUT / 'details'
details.mkdir(exist_ok=True)
old_native = OUT / '03_diffusion_on_motif_native.pdb'
if old_native.exists():
    shutil.move(old_native, details / '03_unaligned_native_export.pdb')
copy(NATIVE / 'motif.pdb', 'details/motif_engine_numbering.pdb')
for name in ('native.npz', 'generated.npz', 'generated-axis.json', 'trace.json',
             'reader-axis.json', 'engine-view.json', 'parent-request.json'):
    copy(NATIVE / name, 'details/' + name)
for name in ('assessment.json', 'receipt.json'):
    copy(RUN / 'assessment' / name, 'details/' + name)

# Confirm the separately extracted fragment really is this call's proposal.
axis = json.loads((NATIVE / 'generated-axis.json').read_text())
coords = np.load(NATIVE / 'generated.npz', allow_pickle=False)['coordinates']
lookup = {(line[21], str(int(line[22:26])), line[12:16].strip()):
          np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
          for line in fragment}
error = max(float(np.max(np.abs(lookup[(a['chain'], a['residue_number'], a['atom_name'])] - xyz)))
            for a, xyz in zip(axis, coords, strict=True))
assert error <= 0.000501, error
exported_fragment = [line for line in lines if line.startswith('ATOM  ')
    and line[21] == 'A' and 73 <= int(line[22:26]) <= 90]
exported_coords = {line[12:16].strip() + ':' + line[22:26]: line[30:54]
                   for line in exported_fragment}
assert len(exported_fragment) == 139
assert all(exported_coords[line[12:16].strip() + ':' + line[22:26]] == line[30:54]
           for line in fragment)
(OUT / 'sources.json').write_text(json.dumps({'files': manifest,
    'fragment_vs_generated_npz_max_coordinate_error_A': error,
    'fixed_motif_fit_max_error_A': fit_error,
    '03_vs_04_fragment_coordinates': 'identical at PDB precision for all 139 atoms',
    'historical_result': 'geometry-rejected; not a validated reconstruction'}, indent=2) + '\n')
print(f'Collected {len(manifest)} files in {OUT}; fragment coordinate error: {error:.6f} A')
