import { describe, expect, it } from 'vitest'
import { buildArgs } from './command-args'
import { demoCommands, pilotRequest } from './pilot'

const request = { workspaceId: 'w', inputFile: 'files/a.pdb' }
function demo(command: string, values: Record<string, unknown> = {}) {
  return pilotRequest({ ...request, command, values }, 'oneq-demo')
}

describe('OneQ demo command admission', () => {
  it('accepts rendered defaults and keeps the pilot separate', () => {
    for (const command of demoCommands) {
      expect(command.batch).toBe(false)
      const fields = command.groups.flatMap(group => group.fields)
      expect(fields.sort()).toEqual(command.flags.map(f => f.flag).sort())
      if (!['diagnose', 'renumber'].includes(command.name)) {
        expect(() => pilotRequest({ ...request, command: command.name })).toThrow(/oneq-pilot/)
      }
      if (['altlocs', 'atom-names'].includes(command.name)) continue
      const defaults = Object.fromEntries(command.flags.filter(f => f.default !== undefined)
        .map(f => [f.flag, f.default]))
      if (command.name === 'pull') defaults['--bond'] = 'H:239:SG K:239:SG'
      if (command.name === 'transplant') Object.assign(defaults, { '--donor': 'files/b.pdb', '--select': 'B' })
      expect(demo(command.name, defaults).command).toBe(command.name)
    }
  })

  it('enforces CPU, offline preparation and the supported topology bundle', () => {
    for (const command of ['minimize', 'zbs']) {
      const args = buildArgs(command, demo(command).values!)
      expect(args).toEqual(expect.arrayContaining(['--no-solvent', '--platform', 'CPU']))
      if (command === 'zbs') expect(args).toEqual(expect.arrayContaining(['--skip-model', '--no-protassign']))
    }
    for (const command of ['prepare', 'protonate']) {
      expect(buildArgs(command, demo(command).values!)).toContain('--no-protassign')
    }
    expect(demo('top').values).toEqual({ '--ff': 'amber19sb' })
    expect(demo('doctor').inputFile).toBeUndefined()
    expect(buildArgs('pull', demo('pull', { '--bond': 'H:239:SG h:239:SG' }).values!))
      .toEqual(['--bond', 'H:239:SG', 'h:239:SG'])
  })

  it('denies specialized routes, unchecked paths, flags and resource overrides', () => {
    const invalid: [string, Record<string, unknown>][] = [
      ['atom-names', {}], ['altlocs', {}], ['homology', {}], ['model', {}],
      ['minimize', { '--platform': 'CUDA' }], ['minimize', { '--max-iter': 0 }],
      ['zbs', { '--max-iter': 1001 }], ['zbs', { '--skip-model': false }],
      ['prepare', { '--ph': 15 }], ['protonate', { '--protassign-binary': 'x' }],
      ['top', { '--pdb': '/tmp/out.pdb' }], ['transplant', { '--donor': '../other.pdb' }],
      ['transplant', { '--donor': 'a.pdb', '--graft': ['/tmp/a.pdb'] }],
      ['pull', { '--bond': 'A:1:CA --output' }], ['puppet', { '--keep': 'A:1,--verbose' }],
      ['puppet', { '--keep': 'A:1-1000000000' }],
    ]
    for (const [command, values] of invalid) {
      expect(() => demo(command, values)).toThrow(/oneq-demo/)
    }
  })
})
