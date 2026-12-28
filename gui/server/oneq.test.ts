import { describe, expect, it, vi } from 'vitest'
import { buildArgs } from './command-args'
import { assertFullMount, demoCommands, fullCommands, oneqRequest, type ServerProfile } from './oneq'
import { childEnvironment } from './dvbfixer-runner'

const request = { workspaceId: 'w', inputFile: 'files/a.pdb' }

it('denies a retired profile even for a command available in both profiles', () => {
  expect(() => oneqRequest({ ...request, command: 'diagnose' }, 'oneq-pilot' as ServerProfile))
    .toThrow(expect.objectContaining({ statusCode: 422, code: 'PILOT_OPERATION_DENIED' }))
})

describe('OneQ full CPU', () => {
  it('only accepts /data as the persistent mount path', () => {
    expect(() => assertFullMount('/data/dvbfixer')).toThrow(/requires DVBFIXER_GUI_DATA_DIR=\/data /)
  })
  it.each(['minimize', 'zbs'])('enforces CPU and no solvent in actual %s argv even for sparse requests', command => {
    const argv = (values: Record<string, unknown>) =>
      buildArgs(command, oneqRequest({ ...request, command, values }, 'oneq-full').values!)
    for (const values of [{}, { '--ff': 'charmm36', '--max-iter': 1000 }]) {
      const args = argv(values)
      expect(args.filter(arg => arg === '--no-solvent')).toHaveLength(1)
      expect(args.filter(arg => arg === '--platform')).toHaveLength(1)
      expect(args[args.indexOf('--platform') + 1]).toBe('CPU')
    }
    for (const values of [{ '--platform': 'CUDA' }, { '--platform': 'OpenCL' }, { '--no-solvent': false },
      { '--max-iter': 0 }, { '--max-iter': 1001 }, { '--max-iter': 1.5 }, { '--model-backend': 'diffusion' }]) {
      expect(() => argv(values)).toThrow(/oneq-full/)
    }
  })

  it('keeps topology and OpenMM force fields separate and rejects custom paths', () => {
    for (const command of ['top', 'prepare', 'protonate', 'minimize', 'pull', 'zbs']) {
      const field = fullCommands().find(c => c.name === command)!.flags.find(f => f.flag === '--ff')!
      const expected = command === 'top' ? ['amber', 'amber19sb', 'charmm'] :
        ['auto', 'amber', 'amber19', 'amber14', 'amber+glycam', 'amber14+glycam',
          'amber+lipid', 'amber+nucleic', 'charmm', 'charmm36', 'charmm2024']
      expect(field).toMatchObject({ type: 'select', multi: false, options: expected,
        default: command === 'top' ? 'amber19sb' : 'auto' })
      const select = (ff: unknown) => oneqRequest({ ...request, command, values: {
        '--ff': ff, ...(command === 'pull' && { '--bond': 'A:3:CA A:4:CA' }),
      } }, 'oneq-full')
      for (const ff of expected) {
        const args = buildArgs(command, select(ff).values!)
        expect(args.slice(args.indexOf('--ff'), args.indexOf('--ff') + 2)).toEqual(['--ff', ff])
      }
      for (const ff of ['custom.xml', ['amber'], command === 'top' ? 'amber19' : 'amber19sb']) {
        expect(() => select(ff)).toThrow()
      }
      expect(demoCommands.find(c => c.name === command)!.flags.some(f => f.flag === '--ff')).toBe(false)
    }
  })

  it('passes validated Minimize controls to the CLI and keeps paths and GPU choices restricted', () => {
    const command = fullCommands().find(c => c.name === 'minimize')!
    const flags = command.flags.map(f => f.flag)
    expect(flags).toHaveLength(19)
    expect(command.groups.flatMap(group => group.fields)).toEqual(flags)
    const minimize = (values: Record<string, unknown>) =>
      oneqRequest({ ...request, command: 'minimize', values }, 'oneq-full')
    const defaults = Object.fromEntries(command.flags.filter(f => f.default !== undefined).map(f => [f.flag, f.default]))
    expect(minimize(defaults).values).toMatchObject({ '--ff': 'auto', '--platform': 'CPU', '--no-solvent': true })
    const args = buildArgs('minimize', minimize({ '--dat': 'runs/a.dat', '--ff': 'amber14', '--weak-k': 0,
      '--restraint-k': 12.5, '--platform': 'Reference', '--obminimize-refine': true, '--obminimize-steps': 50 }).values!)
    expect(args).toEqual(expect.arrayContaining(['--no-solvent', 'runs/a.dat', 'amber14', '0', '12.5', 'Reference', '--obminimize-refine', '50']))
    for (const values of [{ '--ff': '/tmp/custom.xml' }, { '--dat': '../x.dat' }, { '--dat': 'x.pdb' },
      { '--restraint-k': -1 }, { '--weak-k': Infinity }, { '--obminimize-steps': 1001 }, { '--platform': 'OpenCL' },
      { '--no-solvent': false }, { '--extra-ff': 'custom.xml' }]) expect(() => minimize(values)).toThrow()
  })

  it('only enables modeling after runtime validation and rejects GPU overrides', () => {
    try {
      vi.stubEnv('DVBFIXER_MODELLER_FILE', undefined)
      const cpu = (command: string, values = {}, inputFile = request.inputFile) =>
        oneqRequest({ ...request, command, inputFile, values }, 'oneq-full')
      expect(fullCommands()).toHaveLength(23)
      expect(() => cpu('model')).toThrow()
      expect(cpu('zbs').values?.['--skip-model']).toBe(true)
      expect(() => cpu('zbs', { '--skip-model': false })).toThrow()
      expect(() => cpu('msa', {}, '../bad.fa')).toThrow()
      expect(cpu('msa', {}, 'files/seq.fa').inputFile).toBe('files/seq.fa')
      expect(cpu('parametrize', { '--charge-method': 'resp' }).values?.['--qm-engine']).toBe('pyscf')
      expect(() => cpu('parametrize', { '--psi4-env': 'arbitrary' })).toThrow()
      vi.stubEnv('DVBFIXER_MODELLER_FILE', '/tmp/runtime/license')
      expect(fullCommands()).toHaveLength(25)
      expect(cpu('model').command).toBe('model')
      expect(cpu('zbs').values?.['--skip-model']).toBeUndefined()
      expect(() => cpu('model', { '--backend': 'diffusion' })).toThrow()
      expect(() => cpu('minimize', { '--platform': 'CUDA' })).toThrow()
      expect(() => oneqRequest({ ...request, command: 'model' }, 'oneq-demo')).toThrow()
    } finally { vi.unstubAllEnvs() }
  })

  it('isolates Homology subprocesses as well as managed commands', () => {
    const child = childEnvironment({ DVBFIXER_SERVER_PROFILE: 'oneq-full', KEY_MODELLER: 'secret',
      DVBFIXER_AUTH_PRINCIPALS: 'private', DVBFIXER_MODELLER_FILE: '/tmp/runtime/license' })
    expect(child.AMBERHOME).toBe('/opt/cpu')
    expect(child.KEY_MODELLER).toBeUndefined()
    expect(child.DVBFIXER_AUTH_PRINCIPALS).toBeUndefined()
  })
})
function demo(command: string, values: Record<string, unknown> = {}) {
  return oneqRequest({ ...request, command, values }, 'oneq-demo')
}

describe('OneQ demo command admission', () => {
  it('accepts rendered defaults and disables batch mode', () => {
    for (const command of demoCommands) {
      expect(command.batch).toBe(false)
      const fields = command.groups.flatMap(group => group.fields)
      expect(fields.sort()).toEqual(command.flags.map(f => f.flag).sort())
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
