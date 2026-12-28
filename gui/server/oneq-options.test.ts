import { expect, it, vi } from 'vitest'
import { buildArgs } from './command-args'
import { fullCommands, oneqRequest } from './oneq'
import { COMMANDS } from './dvbfixer-spec'
import { capabilities, healthProfile, inputFormat } from '../src/lib/profile'
import { createManagedJobRequest } from '../src/lib/managed-jobs'
import { ManagedJobRequestSchema } from './managed-jobs-schema'
import { Value } from '@sinclair/typebox/value'

it('rejects retired or ambiguous restricted health responses before granting capabilities', () => {
  expect(() => healthProfile({ profile: 'oneq-pilot', cpu: {} })).toThrow(/SERVER_PROFILE/)
  expect(() => healthProfile({ restricted: true })).toThrow(/Unsupported/)
  expect(healthProfile({ restricted: true, temporaryStorage: true })).toBe('oneq-demo')
  expect(healthProfile({ restricted: true, cpu: {} })).toBe('oneq-full')
  expect(healthProfile({})).toBeUndefined()
})

it('shares workspace features with Desktop while keeping local-only actions separate', () => {
  expect(capabilities('oneq-full')).toEqual({ ...capabilities(), reveal: false, diffusion: false })
  expect(capabilities('oneq-demo')).toMatchObject({ attachments: false, trash: false, altlocs: true })
  for (const command of COMMANDS) for (const field of [...command.inputs, ...command.flags.filter(f => f.type === 'artifact')]) {
    expect(inputFormat(command.name, field.flag || field.dest).test('notes.bin')).toBe(false)
  }
})

it.each([true, false])('accounts for every generated command and option in OneQ Full (licensed: %s)', licensed => {
  vi.stubEnv('DVBFIXER_MODELLER_FILE', licensed ? '/runtime/license' : undefined)
  try {
    const full = fullCommands()
    const separate = licensed ? [] : ['homology', 'model']
    expect(COMMANDS.filter(c => !full.some(f => c.name === f.name)).map(c => c.name).sort()).toEqual(separate.sort())
    for (const command of full) {
      const generated = COMMANDS.find(c => c.name === command.name)!
      const accounted = [...command.flags.map(f => f.flag), ...(command.unavailable ?? []).flatMap(([, flags]) => flags)]
      expect(accounted.sort(), command.name).toEqual(generated.flags.map(f => f.flag).sort())
    }
  } finally { vi.unstubAllEnvs() }
})

function args(command: string, values: Record<string, unknown>) {
  const request = oneqRequest({ workspaceId: 'w', inputFile: 'files/input.pdb', command, values }, 'oneq-full')
  return buildArgs(command, request.values!)
}

it('round trips the expanded Full forms and preserves CPU limits', () => {
  vi.stubEnv('DVBFIXER_MODELLER_FILE', '/runtime/license')
  try {
    for (const command of fullCommands()) {
      expect(command.groups.flatMap(group => group.fields)).toEqual(command.flags.map(f => f.flag))
      if (['altlocs', 'atom-names'].includes(command.name)) continue
      const defaults = Object.fromEntries(command.flags.filter(f => f.default !== undefined).map(f => [f.flag, f.default]))
      const inputs: Record<string, string | string[]> = {}
      for (const input of command.inputs) inputs[input.dest] = input.dest === 'component' ? 'FAD'
        : input.multi ? ['a.pdb:A', 'b.cif:a'] : input.dest === 'trajectory' ? 'sample.xtc'
        : input.dest === 'fasta' || command.name === 'msa' ? 'ref.fa' : 'input.pdb'
      const required: Record<string, Record<string, string | string[]>> = {
        transplant: { '--donor': 'original.cif', '--graft': 'other.mmcif' },
        pull: { '--bond': 'A:1:CA B:2:CA' }, homology: { '--template': ['a.pdb'] },
        'component-info': { '--ccd-cif': 'ref.cif' },
        'reconstruct-component': { '--ccd-cif': 'ref.cif', '--ccd-sha256': 'a'.repeat(64), '--chain': 'a',
          '--residue': '123', '--bundle-name': 'result' },
      }
      const request = createManagedJobRequest(command.name, { workspaceId: 'w', inputFile: '', fastaContent: '',
        inputs, values: { ...defaults, ...required[command.name] } })
      expect(Value.Check(ManagedJobRequestSchema, request), command.name).toBe(true)
      expect(() => oneqRequest(request, 'oneq-full'), command.name).not.toThrow()
    }
    const values = { '--cap-termini': true, '--cap-chain': 'D,d', '--fasta': 'files/reference.fa',
      '--align-to-input': false, '--pin-input': false, '--num-loops': 3, '--no-propka': true, '--refine': 'obminimize' }
    const argv = args('zbs', values)
    expect(argv).toEqual(expect.arrayContaining(['--no-solvent', '--no-align-to-input', '--no-pin-input',
      '--no-propka', '--refine', 'obminimize', '--fasta', 'files/reference.fa']))
    expect(argv.slice(argv.indexOf('--cap-chain'), argv.indexOf('--cap-chain') + 4)).toEqual(['--cap-chain', 'D', '--cap-chain', 'd'])
    for (const invalid of [{ '--num-loops': 999 }, { '--fasta': '../private.fa' }, { '--cap-chain': '--help' },
      { '--postflight-report': '/data/test' }, { '--modeller-workers': 5 }]) expect(() => args('zbs', invalid)).toThrow()
    expect(args('diagnose', { '--scope-boundary': 'A:1,A:2;B:5,B:6' })).toEqual([
      '--scope-boundary', 'A:1,A:2', '--scope-boundary', 'B:5,B:6'])
    expect(args('doctor', { '--profile': 'standard', '--addon': ['probe'] })).toContain('probe')
    expect(args('parametrize', { '--name': 'ABC', '--multiplicity': 2 })).toContain('ABC')
    expect(fullCommands().find(c => c.name === 'prepare')?.flags.find(f => f.flag === '--atom-naming')?.default).toBe('gromacs')
    expect(args('prepare', {})).not.toContain('standard')
    expect(args('pull', { '--bond': 'A:1:CA B:2:CA, d:3:SG D:4:SG' })).toEqual([
      '--bond', 'A:1:CA', 'B:2:CA', '--bond', 'd:3:SG', 'D:4:SG'])
    expect(() => args('pull', { '--bond': 'A:1:CA B:2:CA, invalid' })).toThrow()
    expect(() => args('transplant', { '--donor': 'a.bin', '--graft': 'b.pdb' })).toThrow()
    expect(() => args('cluster', {})).toThrow()
    expect(() => args('parametrize', { '--name': '../escape' })).toThrow()
    expect(() => args('msa', { '--template': ['../file.pdb'] })).toThrow()
  } finally { vi.unstubAllEnvs() }
})
