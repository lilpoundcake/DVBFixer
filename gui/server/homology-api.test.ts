import { afterEach, describe, expect, it } from 'vitest'
import fs from 'node:fs'
import os from 'node:os'
import path from 'node:path'
import {
  ensureHomologyStorage, loadHomologyProject, materializeModelInputs, parseFasta,
  parseSequenceArtifact, saveHomologyProject, validatedModelArgs,
  type HomologyProject,
} from './homology-api'

const temporaryDirectories: string[] = []

function temporaryDirectory(): string {
  const directory = fs.mkdtempSync(path.join(os.tmpdir(), 'dvbfixer-gui-test-'))
  temporaryDirectories.push(directory)
  return directory
}

afterEach(() => {
  for (const directory of temporaryDirectories.splice(0)) {
    fs.rmSync(directory, { recursive: true, force: true })
  }
})

function project(id: string, name = id): HomologyProject {
  const now = '2026-01-01T00:00:00.000Z'
  return {
    version: 1, id, name, targetFasta: '>A\nAGS\n', templates: [], engine: 'mafft',
    alignmentGroups: [], modelOptions: { '--num-models': 5, '--md-level': 'fast' },
    createdAt: now, updatedAt: now,
  }
}

describe('homology project materialization', () => {
  it('transports comma/space-separated diffusion seeds as repeated flags', () => {
    for (const seeds of ['1, 17, 148', '1 17 148', [1, 17, 148]]) {
      expect(validatedModelArgs({ '--backend': 'diffusion', '--diffusion-seed': seeds })).toEqual([
        '--backend', 'diffusion', '--diffusion-seed', '1', '--diffusion-seed', '17', '--diffusion-seed', '148',
      ])
    }
    expect(() => validatedModelArgs({ '--backend': 'diffusion', '--diffusion-seed': '1 1' })).toThrow(/unique/)
  })
  it('migrates alternate per-workspace layouts into canonical homology storage idempotently', () => {
    const root = temporaryDirectory()
    const alternate = path.join(root, 'homology_projects', 'legacy')
    fs.mkdirSync(alternate, { recursive: true })
    fs.writeFileSync(path.join(alternate, 'homology-project.json'), JSON.stringify(project('legacy')))
    fs.mkdirSync(path.join(root, 'homology'), { recursive: true })
    fs.writeFileSync(path.join(root, 'homology', 'flat.json'), JSON.stringify(project('flat')))

    expect(ensureHomologyStorage(root)).toBe(path.join(root, 'homology'))
    expect(loadHomologyProject(root, 'legacy').name).toBe('legacy')
    expect(loadHomologyProject(root, 'flat').name).toBe('flat')
    const before = fs.readdirSync(path.join(root, 'homology')).sort()
    ensureHomologyStorage(root)
    expect(fs.readdirSync(path.join(root, 'homology')).sort()).toEqual(before)
    expect(fs.existsSync(path.join(alternate, 'homology-project.json'))).toBe(true)
  })

  it('preserves canonical projects and records conflicting alternate data once', () => {
    const root = temporaryDirectory()
    saveHomologyProject(root, project('shared', 'Canonical'))
    const alternate = path.join(root, 'homology-projects', 'shared')
    fs.mkdirSync(alternate, { recursive: true })
    fs.writeFileSync(path.join(alternate, 'homology-project.json'), JSON.stringify(project('shared', 'Alternate')))

    ensureHomologyStorage(root)
    expect(loadHomologyProject(root, 'shared').name).toBe('Canonical')
    const conflicts = path.join(root, 'homology', '.migration-conflicts')
    expect(fs.readdirSync(conflicts)).toHaveLength(1)
    expect(JSON.parse(fs.readFileSync(path.join(conflicts, fs.readdirSync(conflicts)[0]), 'utf8')).name).toBe('Alternate')
    ensureHomologyStorage(root)
    expect(fs.readdirSync(conflicts)).toHaveLength(1)
  })

  it('skips corrupt migration sources and reports corrupt canonical projects', () => {
    const root = temporaryDirectory()
    const alternate = path.join(root, 'homology_projects', 'broken')
    fs.mkdirSync(alternate, { recursive: true })
    fs.writeFileSync(path.join(alternate, 'homology-project.json'), '{broken')
    expect(() => ensureHomologyStorage(root)).not.toThrow()
    expect(fs.existsSync(path.join(root, 'homology', 'broken', 'homology-project.json'))).toBe(false)

    const canonical = path.join(root, 'homology', 'bad')
    fs.mkdirSync(canonical, { recursive: true })
    fs.writeFileSync(path.join(canonical, 'homology-project.json'), JSON.stringify({ id: 'bad' }))
    expect(() => loadHomologyProject(root, 'bad')).toThrow(/invalid homology project/)
  })

  it('writes project JSON atomically in canonical storage', () => {
    const root = temporaryDirectory()
    const saved = saveHomologyProject(root, project('atomic'))
    expect(saved.updatedAt).toBeTruthy()
    const directory = path.join(root, 'homology', 'atomic')
    expect(fs.readdirSync(directory)).toEqual(['homology-project.json'])
  })

  it('keeps loop preferences dormant for AutoModel and ignores them for diffusion', () => {
    const options = { '--num-models': 5, '--num-loops': 2, '--no-loop-refine': true, '--md-level': 'slow' }
    expect(validatedModelArgs(options)).toEqual(['--num-models', '5', '--no-loop-refine'])
    expect(validatedModelArgs({ ...options, '--no-loop-refine': false })).toEqual([
      '--num-models', '5', '--num-loops', '2', '--md-level', 'slow',
    ])
    expect(validatedModelArgs({ ...options, '--backend': 'diffusion' })).toEqual(
      validatedModelArgs({ '--backend': 'diffusion' }),
    )
    expect(() => validatedModelArgs({ '--no-loop-refine': 'false' })).toThrow(/boolean/)
  })

  it('forwards a bounded worker count only to MODELLER', () => {
    expect(validatedModelArgs({ '--modeller-workers': 1 })).toEqual([])
    expect(validatedModelArgs({ '--modeller-workers': 4 })).toEqual(['--modeller-workers', '4'])
    expect(validatedModelArgs({ '--backend': 'diffusion', '--modeller-workers': 4 }))
      .toEqual(validatedModelArgs({ '--backend': 'diffusion' }))
    for (const workers of [0, 9, 2.5, '2', true]) {
      expect(() => validatedModelArgs({ '--modeller-workers': workers })).toThrow(/integer from 1 to 8/)
    }
  })

  it('accepts only bounded, supported model options', () => {
    expect(validatedModelArgs({ '--num-models': 8, '--md-level': 'slow' })).toEqual([
      '--num-models', '8', '--md-level', 'slow',
    ])
    expect(validatedModelArgs({ '--backend': 'diffusion', '--diffusion-seed': 11 })).toEqual([
      '--backend', 'diffusion', '--diffusion-seed', '11',
    ])
    expect(() => validatedModelArgs({ '-o': '/tmp/escape' })).toThrow(/unsupported homology model option/)
    expect(() => validatedModelArgs({ '--num-models': 0 })).toThrow(/integer from 1 to 1000/)
    expect(validatedModelArgs({ '--num-models': 3, '--num-loops': 1 })).toEqual(['--num-models', '3', '--num-loops', '1'])
    expect(validatedModelArgs({ '--num-loops': '' })).toEqual([])
    expect(() => validatedModelArgs({ '--num-loops': 1.5 })).toThrow(/integer from 1 to 1000/)
    expect(() => validatedModelArgs({ '--md-level': 'arbitrary' })).toThrow(/unsupported value/)
    expect(() => validatedModelArgs({ '--diffusion-seed': 7 })).toThrow(/require --backend diffusion/)
    expect(validatedModelArgs({ '--backend': 'diffusion', '--diffusion-context': 'local', '--diffusion-regenerate-covered': true })).toEqual([
      '--backend', 'diffusion', '--diffusion-seed', '7', '--diffusion-context', 'local', '--diffusion-regenerate-covered',
    ])
    expect(() => validatedModelArgs({ '--backend': 'diffusion', '--diffusion-regenerate-covered': 'true' })).toThrow(/must be boolean/)
    expect(validatedModelArgs({ '--backend': 'diffusion', '--diffusion-regenerate-covered': true, '--diffusion-edit-flanks': 3 })).toEqual([
      '--backend', 'diffusion', '--diffusion-seed', '7', '--diffusion-regenerate-covered', '--diffusion-edit-flanks', '3',
    ])
    expect(() => validatedModelArgs({ '--backend': 'diffusion', '--diffusion-edit-flanks': 3 })).toThrow(/requires covered regeneration/)
  })

  it('parses multiple target chains and rejects duplicate ids', () => {
    expect(parseFasta('>A\nAGS\n>B\nTT\n')).toEqual([
      { id: 'A', sequence: 'AGS' }, { id: 'B', sequence: 'TT' },
    ])
    expect(() => parseFasta('>A\nAA\n>A\nGG\n')).toThrow(/unique/)
  })

  it('uses the mandatory motif for Protpardelle even with old saved panel options', () => {
    for (const mode of ['auto', 'none', 'local', 'full']) {
      expect(validatedModelArgs({ '--backend': 'diffusion', '--diffusion-model': 'protpardelle', '--diffusion-context': mode })).toEqual([
        '--backend', 'diffusion', '--diffusion-seed', '7', '--diffusion-model', 'protpardelle',
      ])
    }
  })

  it('retains Protenix full and motif overrides but migrates legacy panel none to auto', () => {
    for (const mode of ['auto', 'local', 'full']) {
      expect(validatedModelArgs({ '--backend': 'diffusion', '--diffusion-model': 'protenix', '--diffusion-context': mode })).toEqual([
        '--backend', 'diffusion', '--diffusion-seed', '7', '--diffusion-model', 'protenix', '--diffusion-context', mode,
      ])
    }
    expect(validatedModelArgs({ '--backend': 'diffusion', '--diffusion-model': 'protenix', '--diffusion-context': 'none' })).toEqual([
      '--backend', 'diffusion', '--diffusion-seed', '7', '--diffusion-model', 'protenix',
    ])
  })

  it('routes independent anchor-repair and B-weighting opt-outs as booleans', () => {
    expect(validatedModelArgs({ '--backend': 'diffusion', '--no-relax-anchors': true, '--no-anchor-bfactor-weighting': true })).toEqual([
      '--backend', 'diffusion', '--diffusion-seed', '7', '--no-relax-anchors', '--no-anchor-bfactor-weighting',
    ])
    expect(validatedModelArgs({ '--backend': 'diffusion', '--no-relax-anchors': false })).toEqual([
      '--backend', 'diffusion', '--diffusion-seed', '7',
    ])
    for (const flag of ['--no-relax-anchors', '--no-anchor-bfactor-weighting']) {
      expect(() => validatedModelArgs({ '--backend': 'diffusion', [flag]: 'true' })).toThrow(/must be boolean/)
      expect(() => validatedModelArgs({ [flag]: false })).toThrow(/require --backend diffusion/)
    }
  })

  it('extracts target sequences from PDB SEQRES and mmCIF atom_site records', () => {
    const root = temporaryDirectory()
    const pdb = path.join(root, 'target.pdb')
    fs.writeFileSync(pdb, 'SEQRES   1 A    3  ALA GLY SER\nEND\n')
    expect(parseSequenceArtifact(pdb)).toEqual([{ id: 'A', sequence: 'AGS', length: 3 }])

    const cif = path.join(root, 'target.cif')
    fs.writeFileSync(cif, `data_target
loop_
_atom_site.group_PDB
_atom_site.auth_asym_id
_atom_site.auth_seq_id
_atom_site.auth_comp_id
ATOM A 1 ALA
ATOM A 2 GLY
ATOM B 1 SER
#
`)
    expect(parseSequenceArtifact(cif)).toEqual([
      { id: 'A', sequence: 'AG', length: 2 },
      { id: 'B', sequence: 'S', length: 1 },
    ])
  })

  it('returns sequence data suitable for template-chain identity calculations', () => {
    const root = temporaryDirectory()
    const pdb = path.join(root, 'template.pdb')
    fs.writeFileSync(pdb, 'SEQRES   1 A    4  ALA CYS ASP GLU\nEND\n')
    expect(parseSequenceArtifact(pdb)).toEqual([
      { id: 'A', sequence: 'ACDE', length: 4 },
    ])
  })

  it('turns a selected template span into a fragment and padded PIR row', () => {
    const root = temporaryDirectory()
    const run = path.join(root, 'run')
    fs.mkdirSync(run)
    const pdb = path.join(root, 'template.pdb')
    const atom = (serial: number, residue: string, number: number) =>
      `ATOM  ${String(serial).padStart(5)}  CA  ${residue} A${String(number).padStart(4)}       0.000   0.000   0.000  1.00 20.00           C  \n`
    fs.writeFileSync(pdb, atom(1, 'ALA', 1) + atom(2, 'GLY', 2) + atom(3, 'SER', 3))
    const now = new Date().toISOString()
    const project: HomologyProject = {
      version: 1, id: 'project', name: 'target', targetFasta: '>A\nAGS\n', engine: 'mafft',
      templates: [{ id: 'tpl', file: 'template.pdb', chain: 'A', targetChain: 'A' }],
      alignmentGroups: [{
        chainId: 'A',
        rows: [
          { id: 'A', kind: 'target', sequence: 'AGS' },
          { id: 'tpl', kind: 'template', templateId: 'tpl', sequence: 'AGS' },
        ],
        masks: { tpl: [{ start: 1, end: 3 }] }, maskModes: { tpl: 'ranges' },
      }],
      modelOptions: {}, createdAt: now, updatedAt: now,
    }
    const result = materializeModelInputs(root, project, run)
    expect(result.fragments).toHaveLength(1)
    const fragment = fs.readFileSync(result.fragments[0], 'utf8')
    expect(fragment).not.toContain('ALA A   1')
    expect(fragment).toContain('GLY A   2')
    expect(fragment).toContain('SER A   3')
    const pir = fs.readFileSync(result.pir, 'utf8')
    expect(pir).toContain('-GS*')
    expect(pir).toContain('>P1;target')
    expect(pir).toContain('AGS*')
  })

  it('distinguishes a cleared template selection from whole-template default', () => {
    const root = temporaryDirectory()
    const run = path.join(root, 'run')
    fs.mkdirSync(run)
    const pdb = path.join(root, 'template.pdb')
    fs.writeFileSync(pdb, 'ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 20.00           C  \n')
    const now = new Date().toISOString()
    const project: HomologyProject = {
      version: 1, id: 'cleared', name: 'cleared', targetFasta: '>A\nA\n', engine: 'mafft',
      templates: [{ id: 'tpl', file: 'template.pdb', chain: 'A', targetChain: 'A' }],
      alignmentGroups: [{ chainId: 'A', rows: [
        { id: 'A', kind: 'target', sequence: 'A' },
        { id: 'tpl', kind: 'template', templateId: 'tpl', sequence: 'A' },
      ], masks: { tpl: [] }, maskModes: { tpl: 'none' } }],
      modelOptions: {}, createdAt: now, updatedAt: now,
    }
    expect(() => materializeModelInputs(root, project, run)).toThrow(/select no residues/)
  })

  it('rejects a template row mapped to the wrong coordinate sequence', () => {
    const root = temporaryDirectory()
    const run = path.join(root, 'run')
    fs.mkdirSync(run)
    fs.writeFileSync(path.join(root, 'template.pdb'),
      'ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 20.00           C  \n')
    const now = new Date().toISOString()
    const project: HomologyProject = {
      version: 1, id: 'mismatch', name: 'mismatch', targetFasta: '>A\nG\n', engine: 'mafft',
      templates: [{ id: 'tpl', file: 'template.pdb', chain: 'A', targetChain: 'A' }],
      alignmentGroups: [{ chainId: 'A', rows: [
        { id: 'A', kind: 'target', sequence: 'G' },
        { id: 'tpl', kind: 'template', templateId: 'tpl', sequence: 'G' },
      ], masks: {}, maskModes: { tpl: 'all' } }],
      modelOptions: {}, createdAt: now, updatedAt: now,
    }
    expect(() => materializeModelInputs(root, project, run)).toThrow(/first difference at residue 1/)
  })

  it('cuts Modeller fragments from structurally fitted coordinates', () => {
    const root = temporaryDirectory()
    const run = path.join(root, 'run')
    fs.mkdirSync(run)
    const atom = (x: string) => `ATOM      1  CA  ALA A   1      ${x}   0.000   0.000  1.00 20.00           C  \n`
    fs.writeFileSync(path.join(root, 'original.pdb'), atom(' 0.000'))
    fs.writeFileSync(path.join(root, 'fitted.pdb'), atom('42.000'))
    const now = new Date().toISOString()
    const project: HomologyProject = {
      version: 1, id: 'fitted', name: 'fitted', targetFasta: '>A\nA\n', engine: 'mafft',
      templates: [{ id: 'tpl', file: 'original.pdb', fittedFile: 'fitted.pdb', chain: 'A', targetChain: 'A' }],
      alignmentGroups: [{ chainId: 'A', rows: [
        { id: 'A', kind: 'target', sequence: 'A' },
        { id: 'tpl', kind: 'template', templateId: 'tpl', sequence: 'A' },
      ], masks: {}, maskModes: { tpl: 'all' } }],
      modelOptions: {}, createdAt: now, updatedAt: now,
    }
    const result = materializeModelInputs(root, project, run)
    expect(fs.readFileSync(result.fragments[0], 'utf8')).toContain('42.000')
  })

  it('combines selected parts into one coordinate-preserving mosaic known', () => {
    const root = temporaryDirectory()
    const run = path.join(root, 'run')
    fs.mkdirSync(run)
    const atom = (serial: number, residue: string, number: number, x: number) =>
      `ATOM  ${String(serial).padStart(5)}  CA  ${residue} A${String(number).padStart(4)}    ${x.toFixed(3).padStart(8)}   0.000   0.000  1.00 20.00           C  \n`
    fs.writeFileSync(path.join(root, 'left.pdb'), atom(1, 'ALA', 1, 1) + atom(2, 'GLY', 2, 2))
    fs.writeFileSync(path.join(root, 'right.pdb'), atom(1, 'ALA', 1, 31) + atom(2, 'GLY', 2, 32))
    const now = new Date().toISOString()
    const project: HomologyProject = {
      version: 1, id: 'mosaic', name: 'mosaic', targetFasta: '>A\nAG\n', engine: 'mafft',
      templates: [
        { id: 'left', file: 'left.pdb', chain: 'A', targetChain: 'A' },
        { id: 'right', file: 'right.pdb', chain: 'A', targetChain: 'A' },
      ],
      alignmentGroups: [{ chainId: 'A', rows: [
        { id: 'A', kind: 'target', sequence: 'AG' },
        { id: 'left', kind: 'template', templateId: 'left', sequence: 'AG' },
        { id: 'right', kind: 'template', templateId: 'right', sequence: 'AG' },
      ], masks: { left: [{ start: 0, end: 1 }], right: [{ start: 1, end: 2 }] },
      maskModes: { left: 'ranges', right: 'ranges' } }],
      modelOptions: {}, createdAt: now, updatedAt: now,
    }
    const result = materializeModelInputs(root, project, run)
    expect(result.fragments).toHaveLength(1)
    const mosaic = fs.readFileSync(result.fragments[0], 'utf8')
    expect(mosaic).toContain('   1.000')
    expect(mosaic).toContain('  32.000')
    expect(fs.readFileSync(result.pir, 'utf8')).toContain('>P1;selected_template_mosaic')
  })
})
