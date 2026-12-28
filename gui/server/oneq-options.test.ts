import { expect, it, vi } from 'vitest'
import { buildArgs } from './command-args'
import { fullCommands, pilotRequest } from './pilot'
import { COMMANDS } from './dvbfixer-spec'

it.each([true, false])('accounts for every generated command and option in OneQ Full (licensed: %s)', licensed => {
  vi.stubEnv('DVBFIXER_MODELLER_FILE', licensed ? '/runtime/license' : undefined)
  try {
    const full = fullCommands()
    const separate = ['cluster', 'component-info', 'homology', 'reconstruct-component', 'salign', ...(!licensed ? ['model'] : [])]
    expect(COMMANDS.filter(c => !full.some(f => c.name === f.name)).map(c => c.name).sort()).toEqual(separate.sort())
    for (const command of full) {
      const generated = COMMANDS.find(c => c.name === command.name)!
      const accounted = [...command.flags.map(f => f.flag), ...(command.unavailable ?? []).flatMap(([, flags]) => flags)]
      expect(accounted.sort(), command.name).toEqual(generated.flags.map(f => f.flag).sort())
    }
  } finally { vi.unstubAllEnvs() }
})

function args(command: string, values: Record<string, unknown>) {
  const request = pilotRequest({ workspaceId: 'w', inputFile: 'files/input.pdb', command, values }, 'oneq-full')
  return buildArgs(command, request.values!)
}

it('round trips the expanded Full forms and preserves CPU limits', () => {
  vi.stubEnv('DVBFIXER_MODELLER_FILE', '/runtime/license')
  try {
    for (const command of fullCommands()) {
      expect(command.groups.flatMap(group => group.fields)).toEqual(command.flags.map(f => f.flag))
      if (['altlocs', 'atom-names', 'transplant', 'pull', 'doctor', 'msa'].includes(command.name)) continue
      const defaults = Object.fromEntries(command.flags.filter(f => f.default !== undefined).map(f => [f.flag, f.default]))
      expect(() => args(command.name, defaults), command.name).not.toThrow()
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
    expect(() => args('parametrize', { '--name': '../escape' })).toThrow()
    expect(() => args('msa', { '--template': ['../file.pdb'] })).toThrow()
  } finally { vi.unstubAllEnvs() }
})
