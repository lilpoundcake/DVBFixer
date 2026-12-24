"""Read-only curation of actual internal gaps; never mask, repair, or sample."""
from __future__ import annotations

import json
import sys
from collections import Counter, defaultdict
from dataclasses import asdict
from pathlib import Path

from scripts.mac_reconstruction_comparison import digest, save
from scripts.prepare_protein_only_reconstruction import protein_only

from dvbfixer.model.diffusion.protein_atoms import CANONICAL_HEAVY_ATOMS
from dvbfixer.pdbutils.sequence_evidence import observed_peptide_continuity
from dvbfixer.renumber import _AA3TO1, parse_seqres
from dvbfixer.sequence_alignment import align_observed_to_reference


def inventory(text):
    """Observed identities only; alternate coordinates are inventoried, not chosen."""
    lines = text.splitlines()
    targets = parse_seqres(lines)
    chains = defaultdict(dict)
    for line in lines:
        if line.startswith('ATOM  '):
            chains[line[21]].setdefault((line[22:26].strip(),line[26].strip()),[]).append(line)
    gaps, placements, issues = [], {}, []
    for chain,residues in chains.items():
        if chain not in targets:
            raise ValueError(f'no SEQRES for chain {chain}')
        target = ''.join(_AA3TO1[n] for n in targets[chain])
        observed = []
        for key,records in residues.items():
            names = {line[17:20].strip() for line in records}
            if len(names) != 1:
                raise ValueError(f'ambiguous residue chemistry {chain}:{key}')
            name = next(iter(names))
            observed.append(_AA3TO1[name])
            atoms = {line[12:16].strip() for line in records}
            missing = sorted(set(CANONICAL_HEAVY_ATOMS.get(name,()))-atoms)
            altloc = sorted({line[16] for line in records if line[16].strip()})
            partial = sum(float(line[54:60]) != 1 for line in records)
            if name not in CANONICAL_HEAVY_ATOMS or missing or altloc or partial:
                issues.append({'chain':chain,'residue_number':key[0],'insertion_code':key[1],
                    'residue_name':name,'missing_canonical_atoms':missing,'alternate_labels':altloc,
                    'partial_occupancy_records':partial,'canonical':name in CANONICAL_HEAVY_ATOMS})
        continuity = observed_peptide_continuity(lines,chain,tuple(residues))
        alignment = align_observed_to_reference(''.join(observed),target,
            residue_ids=tuple(residues),peptide_continuity=continuity)
        if alignment is None:
            raise ValueError(f'shared sequence placement refused chain {chain}')
        positions = alignment.positions
        keys = list(residues)
        substitutions = sum(observed[i] != target[p] for i,p in enumerate(positions))
        placements[chain] = {'observed_residues':len(keys),'SEQRES_length':len(target),
            'observed_target_positions_1based':[p+1 for p in positions],
            'source_residue_ids':[list(k) for k in keys],
            'unobserved_N_terminal_sequence':target[:positions[0]],
            'unobserved_C_terminal_sequence':target[positions[-1]+1:],
            'ambiguous':alignment.ambiguous,'tie_breaker':alignment.tie_breaker,
            'substitutions':substitutions}
        for i,(left,right) in enumerate(zip(positions,positions[1:])):
            if right == left+1:
                continue
            missing_keys = None
            if (not keys[i][1] and not keys[i+1][1]
                    and int(keys[i+1][0])-int(keys[i][0]) == right-left):
                missing_keys = [str(n) for n in range(int(keys[i][0])+1,int(keys[i+1][0]))]
                if any((n,'') in residues for n in missing_keys):
                    raise ValueError('inferred missing identities are observed')
            gaps.append({'chain':chain,'SEQRES_start_1based':left+2,'SEQRES_stop_1based_inclusive':right,
                'sequence':target[left+1:right],'length':right-left-1,
                'left_anchor':{'residue_number':keys[i][0],'insertion_code':keys[i][1]},
                'right_anchor':{'residue_number':keys[i+1][0],'insertion_code':keys[i+1][1]},
                'missing_source_residue_numbers_if_unambiguous':missing_keys,
                'observed_anchor_peptide_continuity':continuity[i],
                'evidence':'shared affine SEQRES placement between two observed anchors; no artificial deletion'})
    return {'chains':placements,'internal_gaps':gaps,'source_record_issues':issues,
        'observed_protein_chains':list(chains),'observed_residues':sum(len(v) for v in chains.values()),
        'observed_ATOM_records':sum(line.startswith('ATOM  ') for line in lines),
        'REMARK_465_records':[line for line in lines if line.startswith('REMARK 465')],
        'REMARK_350_records':[line for line in lines if line.startswith('REMARK 350')]}


def curate(worktree, evidence):
    provenance = json.loads((evidence/'download-provenance.json').read_text())
    paths = [(row['entry'],Path(row['path']),row) for row in provenance]
    source = worktree/'tests/fixtures/protein_context/5j13_selected.pdb'
    paths.append(('5J13-supplied',source,{'source':'tracked supplied derivative; not pristine RCSB',
         'source_sha256':digest(source),'provenance':'tests/fixtures/README.md'}))
    reports = {}
    for entry,path,origin in paths:
        if digest(path) != origin['source_sha256']:
            raise ValueError('curation source changed')
        text = path.read_text()
        report = inventory(text)
        report.update(entry=entry,source_path=str(path),source_sha256=digest(path),provenance=origin,
            no_observations_removed=True,no_coordinates_changed=True,checkpoint_calls=0,
            runtime_inputs_created=False,execution_ready=False)
        blockers = []
        if any(c['ambiguous'] or c['substitutions'] for c in report['chains'].values()):
            blockers.append('shared placement has residual ambiguity or substitutions')
        if report['source_record_issues']:
            blockers.append('observed atoms have altloc/partial occupancy/missing canonical chemistry; no repair or selection authorized')
        try:
            protein,projection = protein_only(text)
            report['protein_only_projection_inventory'] = projection
            if projection['removed_atoms']:
                report['excluded_heterogen_atom_counts'] = dict(Counter(a['resname'] for a in projection['removed_atoms']))
            # No preprocessing is applied. This temporary derivative is an exact
            # protein-record projection for readiness inspection only.
            if not report['source_record_issues'] and report['internal_gaps']:
                root = evidence/entry
                root.mkdir()
                (root/'protein-only-inspection.pdb').write_text(protein)
                from dvbfixer.model.diffusion.input_geometry import assess_input_geometry
                from dvbfixer.model.diffusion_cli import build_cli_diffusion_request

                seqres = parse_seqres(text.splitlines())
                targets = {c:''.join(_AA3TO1[n] for n in names) for c,names in seqres.items()}
                request = build_cli_diffusion_request(root/'protein-only-inspection.pdb',targets,
                    seeds=(17,29),profile='research-natural-gap-source-v1',no_terminal=True)
                findings = assess_input_geometry(request,protein.encode())
                report['inspection_geometry_findings'] = [asdict(f) for f in findings]
                report['inspection_geometry_error_counts'] = dict(Counter(f.category for f in findings if f.severity.value == 'ERROR'))
                if report['inspection_geometry_error_counts']:
                    blockers.append('unmodified protein projection has severe geometry findings')
        except ValueError as exc:
            blockers.append(str(exc))
        blockers.append('biological assembly/context review and explicit cohort declaration required before sampling')
        report['blockers'] = blockers
        report['scope'] = 'source-inventory shortlist only; terminals excluded from proposed task, every internal gap retained'
        if entry == '5J13-supplied':
            report['target_warning'] = 'SEQRES inventory shown, not approval of this derivative target; supplied companion FASTA differs and needs explicit construct review'
            blockers.append('supplied FASTA versus SEQRES construct decision required')
        save(evidence/f'{entry}-inventory.json',report)
        reports[entry] = report
    save(evidence/'shortlist.json',{'purpose':'show real internal gaps before any model calls',
        'sources':reports,'checkpoint_calls':0,'scientific_qualification':False,
        'excluded_complete_control':'1FR2 has no native internal gaps; prior A45-48 was an artificial holdout',
        'unchanged_negative_control':'1NON previous native collapse/refusals remain; no new run',
        'no_substitution_for_refused_panel':'1TIM and 1A3N refusals remain unchanged'})
    return reports


if __name__ == '__main__':
    reports = curate(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve())
    print(json.dumps({entry:{'gaps':r['internal_gaps'],'blockers':r['blockers']} for entry,r in reports.items()},default=str))
