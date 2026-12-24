"""Full-scaffold panel preparation is reference-blind and identity preserving."""
import json
from pathlib import Path

from scripts.prepare_free_gap_cohort import full_context, masked_source

from dvbfixer.model.diffusion_cli import build_cli_diffusion_request
from dvbfixer.renumber import _AA3TO1, parse_seqres


def test_1fr2_full_context_and_zero_placeholders(tmp_path):
    source = Path(__file__).parent/'fixtures/regressions/1FR2.pdb'
    text = source.read_text()
    masked,reference,selected = masked_source(text, {'chain':'A','residue_numbers':[45,46,47,48]})
    assert len(selected) == 4
    assert reference and all(line[21] == 'A' and int(line[22:26]) in range(45,49) for line in reference.splitlines())
    retained = [line for line in text.splitlines() if line.startswith('ATOM  ') and (line[21],int(line[22:26])) not in {('A',i) for i in range(45,49)}]
    assert [line for line in masked.splitlines() if line.startswith('ATOM  ')] == retained
    path = tmp_path/'source.pdb'
    path.write_text(masked)
    targets = {chain:''.join(_AA3TO1[n] for n in names) for chain,names in parse_seqres(text.splitlines()).items()}
    request = build_cli_diffusion_request(path,targets,seeds=(17,29),profile='protpardelle-1c-cc94-mps-v1',no_terminal=True)
    result = full_context(request,masked,tmp_path/'rfd3')
    assert result == {'atom_count':1689,'fixed_count':1657,'generated_count':32,'contig':['A3-85','B2-132']}
    manifest = json.loads((tmp_path/'rfd3/manifest.json').read_text())
    assert all(row['coordinates'] == [0.,0.,0.] for row in manifest['axis'] if not row['fixed'])
    assert manifest['physical_chains'] == ['A','B']
    assert not manifest['heldout_coordinates_supplied']
    altered = ''.join(line[:30]+' 999.000 999.000 999.000'+line[54:] if line in reference.splitlines(keepends=True) else line for line in text.splitlines(keepends=True))
    assert masked_source(altered, {'chain':'A','residue_numbers':[45,46,47,48]})[0] == masked
