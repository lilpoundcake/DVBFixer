"""Recover retained seed-7 files without new sampling or coordinate changes."""
import hashlib
import json
import shutil
import tarfile
from collections import defaultdict
from pathlib import Path

OUT = Path(__file__).resolve().parent
ROOT = OUT.parent
PROJECT = ROOT / 'tmp/real-complex-cc94-2026-11-06/managed-execution/data/projects/real-complex-1g9m-cc94-mps-cb11fd48'
RUN = PROJECT / 'runs/job_1cef5897-159b-4326-8343-5afe4a7f53cf'
RESULT = RUN / 'result'
PREFIX = 'protpardelle-1c-cc94-seed-7-staged'
manifest = []


def save(name, data, source, operation='byte-identical copy'):
    path = OUT / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    manifest.append({'file': name, 'source': source, 'operation': operation,
                     'sha256': hashlib.sha256(data).hexdigest()})


def copy(path, name):
    save(name, path.read_bytes(), str(path.relative_to(ROOT)))


def atom_lines(data):
    return [line for line in data.decode().splitlines(keepends=True)
            if line.startswith(('ATOM  ', 'HETATM'))]


def key(line):
    return (line[21], line[22:26].strip(), line[26].strip(), line[12:16].strip())


def identity(atom):
    return (atom['chain'], atom['residue_number'], atom['insertion_code'], atom['atom_name'])


def pdb(lines):
    # End every discontinuous selected sequence span; do not invent bonds over crops.
    output = []
    previous = None
    for line in lines:
        residue = key(line)[:3]
        if previous is not None and residue != previous:
            if residue[0] != previous[0] or int(residue[1]) != int(previous[1]) + 1:
                output.append('TER\n')
        output.append(line)
        previous = residue
    return (''.join(output) + 'TER\nEND\n').encode()


source = (PROJECT / '1G9M.pdb').read_bytes()
raw = (RESULT / (PREFIX + '.raw.pdb')).read_bytes()
final = (RESULT / (PREFIX + '.pdb')).read_bytes()
source_atoms = {key(line): line for line in atom_lines(source)}
raw_atoms = {key(line): line for line in atom_lines(raw)}
final_atoms = {key(line): line for line in atom_lines(final)}
copy(PROJECT / '1G9M.pdb', '01_input.pdb')
copy(RESULT / (PREFIX + '.pdb'), '06_final_structure.pdb')
copy(RESULT / (PREFIX + '.raw.pdb'), 'details/full_raw_structure.pdb')
for suffix in ('.diffusion.json', '.refinement-report.json', '.refinement-evidence.json',
               '.sampler-trace.json', '.dat'):
    copy(RESULT / (PREFIX + suffix), 'details/' + PREFIX + suffix)
copy(RESULT / 'seed-outcomes.json', 'details/seed-outcomes.json')

report = json.loads((RESULT / (PREFIX + '.refinement-report.json')).read_text())
assert report['attempts'][-1]['stage'] == 'generated-only'
assert report['attempts'][-1]['assessment'] == {'issues': [], 'admission_failures': []}
publication = json.loads((RESULT / (PREFIX + '.diffusion.json')).read_text())
for artifact in publication['artifacts']:
    assert hashlib.sha256((RESULT / artifact['path']).read_bytes()).hexdigest() == artifact['sha256']

coordinate_lookup = defaultdict(list)
for line in source_atoms.values():
    coordinate_lookup[(line[12:20], line[30:54])].append(line)

checks = []
with tarfile.open(RUN / 'diagnostics.tar.gz') as archive:
    names = archive.getnames()

    def archived(ending):
        matches = [name for name in names if name.endswith('/' + ending)]
        assert len(matches) == 1, matches
        member = matches[0]
        return archive.extractfile(member).read(), str((RUN / 'diagnostics.tar.gz').relative_to(ROOT)) + '::' + member

    request_bytes, origin = archived('request.json')
    request = json.loads(request_bytes)
    assert hashlib.sha256(source).hexdigest() == request['normalized_pdb']['sha256']
    save('details/request.json', request_bytes, origin)
    for i, gap in enumerate(request['gaps']):
        generated_residues = {(a['chain'], a['residue_number'], a['insertion_code'])
                              for a in gap['generated_residues']}
        label = gap['chain'] + gap['generated_residues'][0]['residue_number'] + '-' + gap['generated_residues'][-1]['residue_number']
        base = '' if i == 1 else 'other_gaps/' + label + '/'
        motif_bytes, origin = archived(f'seed-7/raw/gap-{i}/motif-1.pdb')
        save(f'details/gap-{i}/motif_engine_numbering.pdb', motif_bytes, origin)
        matched = []
        for line in atom_lines(motif_bytes):
            options = coordinate_lookup[(line[12:20], line[30:54])]
            assert len(options) == 1, (label, line, options)
            matched.append(options[0])
        motif_keys = {key(line) for line in matched}
        save(base + '02_motif_input.pdb', pdb(matched), origin,
             'source atom records selected by unique exact name/resname/coordinates; no coordinate changes')
        for filename, atoms in (('03_diffusion_on_motif_raw.pdb', raw_atoms),
                                 ('04_diffusion_on_motif_refined.pdb', final_atoms)):
            selected = [line for line in atoms.values()
                        if key(line) in motif_keys or key(line)[:3] in generated_residues]
            save(base + filename, pdb(selected), str((RESULT / (PREFIX + ('.raw.pdb' if atoms is raw_atoms else '.pdb'))).relative_to(ROOT)),
                 'exact atom-line selection: local motif plus this generated gap; no fitting')
        fragment = [line for line in final_atoms.values() if key(line)[:3] in generated_residues]
        fragment_keys = {key(line) for line in fragment}
        expected = {identity(a) for a in request['generated_atoms'] if identity(a)[:3] in generated_residues}
        assert fragment_keys == expected
        save(base + '05_inserted_fragment.pdb', pdb(fragment), str((RESULT / (PREFIX + '.pdb')).relative_to(ROOT)),
             'exact generated atom-line extraction from accepted final structure')
        # Cross-check the raw per-call proposal against the published raw assembly.
        candidate, candidate_origin = archived(f'seed-7/raw/gap-{i}/candidate.pdb')
        per_call = {key(line): line for line in atom_lines(candidate)}
        assert all(per_call[k][30:54] == raw_atoms[k][30:54] for k in fragment_keys)
        for filename in ('native-0.npz', 'native-axis-0.json', 'summary.json', 'sampler-trace.json'):
            data, member_origin = archived(f'seed-7/raw/gap-{i}/' + filename)
            save(f'details/gap-{i}/' + filename, data, member_origin)
        raw_local = {key(line): line for line in atom_lines((OUT / (base + '03_diffusion_on_motif_raw.pdb')).read_bytes())}
        refined_local = {key(line): line for line in atom_lines((OUT / (base + '04_diffusion_on_motif_refined.pdb')).read_bytes())}
        assert all(raw_local[k][30:54] == raw_atoms[k][30:54] for k in fragment_keys)
        assert all(refined_local[k][30:54] == final_atoms[k][30:54] for k in fragment_keys)
        assert all(source_atoms[k][30:54] == final_atoms[k][30:54] == raw_atoms[k][30:54] for k in motif_keys)
        checks.append({'gap': label, 'motif_atoms': len(motif_keys), 'generated_atoms': len(fragment),
                       'raw_matches_per_call': True, 'refined_fragment_matches_final': True,
                       'observed_motif_coordinates_unchanged': True})
    generated_all = {identity(a) for a in request['generated_atoms']}
    assert all(k in final_atoms and line[30:54] == final_atoms[k][30:54]
               for k, line in source_atoms.items() if k not in generated_all)

save('details/verification.json', (json.dumps({'checks': checks,
    'all_observed_source_coordinates_unchanged': True,
    'published_artifact_hashes_verified': True,
    'selected_stage': 'generated-only', 'final_geometry_issues': []}, indent=2) + '\n').encode(),
    'collect.py', 'independent exact-coordinate and retained-report checks')
(OUT / 'sources.json').write_text(json.dumps(manifest, indent=2) + '\n')
print(json.dumps(checks, indent=2))
