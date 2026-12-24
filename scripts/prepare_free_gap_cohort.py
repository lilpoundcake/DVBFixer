"""Prepare the declared full-scaffold free-gap panel, without repairing observations."""
from __future__ import annotations

import argparse
import json
from collections import Counter, defaultdict
from dataclasses import asdict
from io import StringIO
from pathlib import Path

from scripts.mac_reconstruction_comparison import digest, save, target_axis
from scripts.prepare_protein_only_reconstruction import protein_only, residue_key

from dvbfixer.model.diffusion.contract import AtomIdentity
from dvbfixer.model.diffusion.protein_atoms import _CANONICAL_ONE_TO_THREE, CANONICAL_HEAVY_ATOMS
from dvbfixer.model.diffusion_cli import build_cli_diffusion_request
from dvbfixer.renumber import parse_seqres


def masked_source(text, holdout):
    """Remove only declared observations and records referring to those atoms."""
    selected = {(holdout['chain'], str(n), '') for n in holdout['residue_numbers']}
    lines = text.splitlines(keepends=True)
    removed = {int(line[6:11]) for line in lines
               if line.startswith(('ATOM  ', 'HETATM')) and residue_key(line) in selected}
    reference, retained = [], []
    for line in lines:
        record = line[:6].strip()
        if record in {'ATOM', 'HETATM', 'ANISOU', 'SIGATM', 'SIGUIJ'} and int(line[6:11]) in removed:
            reference.append(line)
            continue
        if record == 'CONECT':
            ends = [int(line[i:i+5]) for i in range(6, len(line.rstrip()), 5) if line[i:i+5].strip()]
            if set(ends) & removed:
                continue
        if record in {'LINK', 'SSBOND'}:
            ends = ((line[21], line[22:26].strip(), line[26].strip()),
                    (line[51], line[52:56].strip(), line[56].strip())) if record == 'LINK' else (
                    (line[15], line[17:21].strip(), line[21].strip()),
                    (line[29], line[31:35].strip(), line[35].strip()))
            if selected & set(ends):
                raise ValueError('holdout participates in an explicit crosslink')
        if record == 'MASTER':
            continue
        retained.append(line)
    if not removed:
        raise ValueError('holdout removed no observations')
    return ''.join(retained), ''.join(reference), selected


def retained_geometry(text, selected):
    # Delete from the full topology: loading masked PDB directly can fabricate a
    # peptide bond over a numbering gap. This is OpenMM, not licensed MODELLER.
    from openmm.app import Modeller, PDBFile

    from dvbfixer.diagnose.chemistry import (
        check_backbone_bond_angles,
        check_bond_lengths,
        check_peptide_omegas,
    )
    from dvbfixer.diagnose.steric import clashes_python
    from dvbfixer.ffutils.geometry import find_d_residues

    pdb = PDBFile(StringIO(text))
    model = Modeller(pdb.topology, pdb.positions)
    model.delete([a for a in model.topology.atoms() if (
        a.residue.chain.id, str(a.residue.id), a.residue.insertionCode.strip()) in selected])
    findings = []
    for check in (check_bond_lengths, check_backbone_bond_angles, check_peptide_omegas):
        findings.extend(check(model.topology, model.positions))
    findings.extend(clashes_python(model.topology, model.positions, clash_warn_a=.6, clash_error_a=.9))
    return {'findings': [asdict(f) for f in findings],
            'error_counts': dict(Counter(f.category for f in findings if f.severity.value == 'ERROR')),
            'D_residues': find_d_residues(model.topology, model.positions),
            'topology': 'full source followed by OpenMM atom deletion; no gap-spanning bond invention'}


def full_context(request, source, output):
    """Canonical zero placeholders; all physical protein chains in the same frame."""
    observed = {}
    for line in source.splitlines(keepends=True):
        if line.startswith(('ATOM  ', 'HETATM')):
            atom = AtomIdentity(*residue_key(line), line[12:16].strip())
            if atom in observed:
                raise ValueError('duplicate source atom')
            observed[atom] = line
    generated = set(request.generated_atoms)
    if set(observed) != set(request.fixed_atoms):
        raise ValueError('request dropped observed context')
    axes = target_axis(request)
    rows, axis, masks, contigs = [], [], {}, []
    for target in request.target_sequences:
        residues = axes[target.chain]
        numbers = [int(r.residue_number) for r in residues]
        if any(r.insertion_code for r in residues) or numbers != list(range(numbers[0], numbers[-1]+1)):
            raise ValueError('native numeric contig would change exact target order')
        contigs.append(f'{target.chain}{numbers[0]}-{numbers[-1]}')
        for symbol, residue in zip(target.sequence, residues):
            name = _CANONICAL_ONE_TO_THREE[symbol]
            atoms = {AtomIdentity(residue.chain, residue.residue_number, '', n) for n in CANONICAL_HEAVY_ATOMS[name]}
            actual = {a for a in observed if (a.chain, a.residue_number, a.insertion_code) ==
                      (residue.chain, residue.residue_number, '')}
            if actual | (atoms & generated) != atoms or actual & generated:
                raise ValueError(f'incomplete canonical observed residue: {residue}')
            masks[f'{residue.chain}{residue.residue_number}'] = '' if atoms <= generated else 'ALL'
            for atom_name in CANONICAL_HEAVY_ATOMS[name]:
                atom = AtomIdentity(residue.chain, residue.residue_number, '', atom_name)
                line = observed.get(atom)
                if line is None:
                    field = f' {atom_name:<3}' if len(atom_name) < 4 else atom_name
                    line = (f'ATOM  {len(axis)+1:5d} {field} {name:3s} {residue.chain}{int(residue.residue_number):4d}    '
                            f'{0:8.3f}{0:8.3f}{0:8.3f}{1:6.2f}{0:6.2f}          {atom_name[0]:>2s}\n')
                elif line[17:20].strip() != name:
                    raise ValueError('observed sequence mismatch')
                rows.append(line[:6]+f'{len(axis)+1:5d}'+line[11:])
                xyz = [float(line[i:i+8]) for i in (30, 38, 46)]
                axis.append({'atom': asdict(atom), 'residue_name': name, 'fixed': atom in observed, 'coordinates': xyz})
        rows.append('TER\n')
    if {AtomIdentity(**row['atom']) for row in axis} != set(observed) | generated:
        raise ValueError('full context atom ownership changed')
    output.mkdir()
    (output/'conditioning.pdb').write_text(''.join(rows)+'END\n')
    save(output/'input.json', {'panel': {'input': str(output/'conditioning.pdb'), 'contig': ',/0,'.join(contigs),
         'select_fixed_atoms': masks, 'select_unfixed_sequence': False, 'plddt_enhanced': True}})
    save(output/'manifest.json', {'axis': axis, 'source_sha256': request.normalized_pdb.sha256,
         'physical_chains': list(axes), 'full_observed_context': True, 'heldout_coordinates_supplied': False,
         'generated_coordinates': 'zero placeholders', 'fixed_atom_records': 'only serial field reindexed in engine copy'})
    return {'atom_count': len(axis), 'fixed_count': len(observed), 'generated_count': len(generated), 'contig': contigs}


def prepare(declaration, worktree, output):
    plan = json.loads(declaration.read_text())
    output.mkdir(parents=True, exist_ok=False)
    save(output/'declaration-binding.json', {'path': str(declaration), 'sha256': digest(declaration), 'new_model_calls': 0})
    outcomes = {}
    one_letter = {v:k for k,v in _CANONICAL_ONE_TO_THREE.items()}
    for case in plan['cases']:
        root = output/case['case_id']
        root.mkdir()
        source = worktree/case['source_relative']
        if digest(source) != case['source_sha256']:
            raise ValueError('declared source digest changed')
        report = {'case': case['case_id'], 'source_sha256': digest(source), 'executed_seeds': [], 'repaired': False}
        try:
            text, projection = protein_only(source.read_text())
            save(root/'protein-only-projection.json', projection)
            residues = defaultdict(list)
            for line in text.splitlines(keepends=True):
                if line.startswith(('ATOM  ', 'HETATM')):
                    residues[residue_key(line)].append(line)
            for key, lines in residues.items():
                name = lines[0][17:20].strip()
                atoms = [line[12:16].strip() for line in lines]
                if (name not in CANONICAL_HEAVY_ATOMS or len(set(atoms)) != len(atoms)
                        or not set(CANONICAL_HEAVY_ATOMS[name]) <= set(atoms)
                        or any(line[16].strip() or float(line[54:60]) != 1 or line[76:78].strip() in {'H','D'} for line in lines)):
                    raise ValueError(f'ambiguous/incomplete/noncanonical observed residue {key}')
            masked, reference, selected = masked_source(text, case['holdout'])
            # Kept separate from every path consumed by the engine.
            (root/'heldout-evaluation-only.pdb').write_text(reference+'END\n')
            (root/'source.pdb').write_text(masked)
            geometry = retained_geometry(text, selected)
            save(root/'retained-scaffold-geometry.json', geometry)
            if geometry['error_counts'] or geometry['D_residues']:
                raise ValueError('immutable retained scaffold fails geometry admission')
            seqres = parse_seqres(text.splitlines())
            targets = {chain: ''.join(one_letter[n] for n in names) for chain,names in seqres.items()}
            if set(targets) != set(case['all_observed_protein_chains']):
                raise ValueError('SEQRES does not cover exact full observed context')
            request = build_cli_diffusion_request(root/'source.pdb', targets, seeds=(17,29),
                profile='protpardelle-1c-cc94-mps-v1', no_terminal=True)
            # The profile above supplies the shared schema/masks only; it is NOT
            # an execution directive or a claim that RFD3 is a public profile.
            (root/'request.json').write_text(request.to_json())
            generated_residues = {(a.chain,a.residue_number,a.insertion_code) for a in request.generated_atoms}
            if not selected <= generated_residues:
                raise ValueError('shared sequence placement changed the declared holdout')
            context = full_context(request, masked, root/'rfd3')
            report.update(status='admitted', context=context,
                target_lengths={t.chain:len(t.sequence) for t in request.target_sequences},
                seqres_lengths={k:len(v) for k,v in targets.items()},
                all_generated_residues=sorted(generated_residues), no_terminal=True,
                request_profile_role='schema/mask construction only; RFD3 execution is private and separate')
        except ValueError as exc:
            report.update(status='source-admission-refusal', reason=str(exc))
        save(root/'admission.json', report)
        outcomes[case['case_id']] = report
    save(output/'source-admission-summary.json', outcomes)
    return outcomes


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('declaration','worktree','output'):
        parser.add_argument('--'+name, type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(prepare(args.declaration.resolve(), args.worktree.resolve(), args.output.resolve()), default=str))
