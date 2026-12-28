import fs from 'node:fs'
import path from 'node:path'
import { COMMANDS } from './dvbfixer-spec'
import type { ManagedJobRequest } from './managed-jobs'

export type ServerProfile = 'oneq-pilot' | 'oneq-demo' | 'oneq-full'
export const modellerReady = () => Boolean(process.env.DVBFIXER_MODELLER_FILE)
export const DEMO_ROOT = '/tmp/dvbfixer'

const choices = new Map<string, Record<string, string[]>>([
  ['diagnose', { '--format': ['text', 'json'] }],
  ['renumber', { '--scheme': ['seqres'] }],
])

export const pilotCommands = COMMANDS.filter(c => choices.has(c.name)).map(command => {
  const allowed = choices.get(command.name)!
  const flags = command.flags.filter(f => Object.hasOwn(allowed, f.flag))
    .map(f => ({ ...f, options: allowed[f.flag] }))
  const groups = command.groups.map(group => ({
    ...group, fields: group.fields.filter(key => Object.hasOwn(allowed, key)),
  })).filter(group => group.fields.length)
  return { ...command, flags, groups, batch: false }
})

// Explicit opt-in for each demo control. Never expose a new CLI path, executable
// or backend merely because it was added to the generated GUI contract.
const demoFields = new Map<string, string[]>([
  ['split', ['--keep-water', '--keep-heterogens', '--renumber', '--unique-molecule-chains']],
  ['renumber', ['--scheme', '--keep-water', '--rename', '--number-from-1']],
  ['altlocs', []],
  ['prepare', ['--ph', '--his-default', '--atom-naming', '--keep-water', '--strip-heterogens', '--rename']],
  ['minimize', ['--ph', '--max-iter', '--atom-naming', '--keep-water', '--strip-heterogens', '--rename']],
  ['protonate', ['--ph', '--his-default', '--atom-naming', '--keep-water', '--no-hydrogens']],
  ['diagnose', ['--format', '--severity', '--include-water']],
  ['rename', ['--verbose']],
  ['atom-names', ['--target-ff', '--profile', '--infer-protonation', '--dry-run']],
  ['top', ['--water', '--ignh', '--merge']],
  ['conect', ['--force', '--include-protein-backbone']],
  ['puppet', ['--keep']],
  ['pull', ['--bond', '--max-iter', '--rename']],
  ['convert', ['--to-amber', '--to-charmm', '--no-roh']],
  ['transplant', ['--donor', '--graft', '--select', '--superpose']],
  ['doctor', ['--format']],
  ['zbs', ['--ph', '--max-iter', '--skip-minimize', '--number-from-1']],
])

const demoDefaults = new Map<string, Record<string, string | boolean>>([
  ['prepare', { '--protassign': false, '--atom-naming': 'standard' }],
  ['protonate', { '--protassign': false }],
  ['minimize', { '--no-solvent': true, '--platform': 'CPU' }],
  ['zbs', { '--skip-model': true, '--no-protassign': true, '--no-solvent': true, '--platform': 'CPU' }],
  ['top', { '--ff': 'amber19sb' }],
])

function commands(full: boolean, licensed: boolean) {
  const fields = new Map(demoFields)
  if (full) {
    const add = (name: string, ...flags: string[]) => fields.set(name, [...(fields.get(name) || []), ...flags])
    add('msa', '--engine', '--format', '--template', '--list-engines')
    add('parametrize', '--charge-method', '--net-charge', '--multiplicity', '--name', '--qm-method', '--keep-intermediate')
    add('doctor', '--profile', '--addon')
    add('atom-names', '--variant-overrides')
    add('diagnose', '--clash-mode', '--probe-radii')
    add('prepare', '--backend', '--protassign')
    add('protonate', '--protassign')
    for (const name of ['top', 'prepare', 'protonate', 'pull', 'minimize', 'zbs']) add(name, '--ff')
    add('minimize', '--dat', '--parametrize-ligands', '--restraint-k', '--weak-k',
      '--rebuild-h', '--no-infer-conect', '--obminimize-refine', '--obminimize-ff',
      '--obminimize-steps', '--refine-heterogens-only', '--platform', '--verbose')
    add('split', '--assembly', '--distance-cutoff', '--gap-cutoff', '--no-distance', '--max-chains', '--no-renumber')
    add('renumber', '--fasta', '--chain-scheme')
    add('prepare', '--propka')
    for (const name of ['prepare', 'zbs']) add(name, '--cys-ss-pka', '--no-heterogen-h', '--smiles',
      '--cap-termini', '--cap-chain', '--mutate', '--no-infer-conect')
    add('protonate', '--backend', '--propka', '--cys-disulfide-pka', '--summary')
    add('diagnose', '--only', '--clash-cutoff', '--scope-residue', '--scope-boundary')
    add('top', '--ion-set', '--ss', '--his', '--protonate', '--keep-all-hydrogens', '--no-infer-conect', '--acpype')
    add('pull', '--target-distance', '--anchor', '--radius')
    add('convert', '--no-infer-conect')
    add('transplant', '--align', '--no-infer-conect')
    add('zbs', '--backend', '--no-protassign', '--no-propka', '--his-default', '--fasta',
      '--atom-naming', '--parametrize-ligands', '--skip-renumber', '--skip-prepare', '--strip-heterogens',
      '--rename', '--rebuild-h', '--restraint-k', '--refine', '--refine-heterogens-only', '--keep-water',
      '--keep-interim', '--dry-run', '--no-postflight', '--strict-postflight', '--align-to-input', '--platform')
    for (const name of ['split', 'renumber', 'prepare', 'protonate', 'diagnose', 'top', 'conect', 'pull',
      'convert', 'transplant', 'parametrize', 'msa', 'zbs']) add(name, '--verbose')
    if (licensed) {
      add('model', '--fasta', '--number-from-1', '--num-models', '--keep-water', '--strip-heterogens',
        '--no-infer-conect', '--keep-workdir', '--verbose')
      add('zbs', '--skip-model')
      for (const name of ['model', 'zbs']) add(name, '--no-terminal', '--md-level', '--num-loops',
        '--num-output', '--modeller-workers', '--pin-input')
    }
  }
  return COMMANDS.filter(c => fields.has(c.name)).map(command =>
    restrictCommand(command, fields.get(command.name)!, full, licensed))
}

const fullLimitations: Record<string, [string, string[]][]> = {
  altlocs: [['Managed by the interactive alternate location panel', ['--selection-plan', '--policy', '--prefer',
    '--fallback', '--select', '--dry-run', '--include-structure']]],
  prepare: [['The run directory determines the output path', ['--dat']]],
  top: [['The run directory determines the output path', ['--pdb']], ['Only installed force fields are available', ['--ff-dir']]],
  protonate: [['The server supplies the executable', ['--protassign-binary']]],
  'atom-names': [['The naming API returns a structured report', ['--verbose']]],
  transplant: [['GROMACS relaxation is unavailable in this image', ['--relax', '--relax-stages', '--gromacs']]],
  parametrize: [
    ['RESP uses PySCF with server resource limits', ['--qm-engine', '--qm-nthreads', '--qm-memory']],
    ['No Gaussian or PSI4 runtime', ['--psi4-env', '--gen-gaussian', '--gaussian-log', '--gaussian-method', '--gaussian-mem', '--gaussian-nproc']],
  ],
  minimize: [['Vacuum only', ['--no-solvent', '--padding']], ['Only installed force fields are available', ['--extra-ff']]],
  zbs: [['Vacuum only', ['--no-solvent']], ['Only installed force fields are available', ['--extra-ff']],
    ['The run directory determines the output path', ['--postflight-report']]],
}
for (const name of ['model', 'zbs']) {
  const limits = fullLimitations[name] ??= []
  limits.push(['No diffusion runtime', [name === 'model' ? '--backend' : '--model-backend',
    '--no-relax-anchors', '--no-anchor-bfactor-weighting', '--diffusion-model', '--diffusion-seed',
    '--diffusion-timeout', '--diffusion-context', ...(name === 'model' ? ['--diffusion-heterogen-smiles'] : [])]])
}

function restrictCommand(command: typeof COMMANDS[number], keys: string[], full: boolean, licensed: boolean) {
  const flags = command.flags.filter(f => keys.includes(f.flag)).map(f => {
    if (command.name === 'parametrize' && f.flag === '--name') return { ...f, default: 'LIG', help: 'Molecule name: 1–3 uppercase letters or digits, starting with a letter.' }
    if (f.flag === '--qm-method') return { ...f, type: 'select' as const, options: ['HF/6-31G*', 'HF/6-31G', 'B3LYP/6-31G*'] }
    if (f.flag === '--ff') {
      if (command.name === 'top') return { ...f, label: 'Force field', default: 'amber19sb',
        help: 'GROMACS: amber19sb (protein only), amber (Amber99SB-ILDN/Lipid21), charmm (CHARMM36 LJ-PME).' }
      return { ...f, type: 'select' as const, label: 'Force field', multi: false,
        default: 'auto', options: ['auto', 'amber', 'amber19', 'amber14', 'amber+glycam', 'amber14+glycam',
          'amber+lipid', 'amber+nucleic', 'charmm', 'charmm36', 'charmm2024'],
        help: 'OpenMM: auto detects residue names. Amber uses ff19SB; CHARMM uses CHARMM36. The tleap-reduce preparation step uses its own AMBER parameters.' }
    }
    if (full && Object.hasOwn(bounds, f.flag)) {
      const [min, max, step] = bounds[f.flag]
      return { ...f, min, max, step }
    }
    if (command.name === 'minimize' || command.name === 'zbs') {
      if (f.flag === '--platform') return { ...f, default: 'CPU', options: ['CPU', 'Reference'],
        help: 'OpenMM platform. Reference is slower and intended for comparisons.' }
      if (f.flag === '--dat') return { ...f, label: 'Restraint data', help: 'Use a matching workspace .dat file or detect it beside the input.' }
      if (['--max-iter', '--obminimize-steps'].includes(f.flag)) return { ...f, min: 1, max: 1000, step: 1 }
      if (['--restraint-k', '--weak-k'].includes(f.flag)) return { ...f, min: 0, step: 'any' as const }
    }
    if (command.name === 'prepare' && f.flag === '--atom-naming') return { ...f, default: 'standard' }
    if (!full && f.flag === '--scheme') return { ...f, options: ['seqres'] }
    if (f.flag === '--water') return { ...f, options: f.options?.filter(option => option !== 'tip4p') }
    if (f.flag === '--bond') return { ...f, help: 'One pair of atoms, e.g. H:239:SG K:239:SG. Use a prepared PDB.' }
    if (f.flag === '--keep') return { ...f, help: 'Repeat the chain for each residue or range, e.g. A:100,A:105-110.' }
    return f
  })
  const groups = command.groups.map(group => ({
    ...group, fields: group.fields.filter(key => keys.includes(key)),
  })).filter(group => group.fields.length)
  const descriptions: Record<string, string> = {
    prepare: full ? command.description : 'Legacy preparation with PDBFixer and PROPKA, without Reduce.',
    protonate: full ? command.description : 'Legacy protonation with PROPKA, without Reduce.',
    minimize: 'OpenMM CPU minimization without solvent. Maximum 1000 iterations.',
    zbs: full ? `CPU pipeline without solvent. ${licensed ? 'MODELLER enabled.' : 'Modeling skipped.'}`
      : 'Renumber, prepare and optionally minimize on CPU. No modeling, Reduce or solvent.',
    top: full ? 'Generate a GROMACS topology using the selected force field.'
      : 'Generate Amber19SB GROMACS topology. Use Prepare with standard atom naming first.',
  }
  const description = descriptions[command.name] ?? command.description
  const unavailable = [...(fullLimitations[command.name] ?? [])]
  if (!licensed && command.name === 'zbs') unavailable.push(['MODELLER license required', [
    '--skip-model', '--no-terminal', '--md-level', '--num-loops', '--num-output', '--modeller-workers', '--pin-input']])
  return { ...command, description, flags, groups, batch: false, ...(full && { unavailable }) }
}

const bounds: Record<string, [number, number, number | 'any']> = {
  '--multiplicity': [1, 10, 1],
  '--num-models': [1, 10, 1], '--num-loops': [1, 10, 1], '--num-output': [1, 10, 1],
  '--modeller-workers': [1, 4, 1], '--distance-cutoff': [0.01, 100, 'any'], '--gap-cutoff': [0, 9999, 1],
  '--max-chains': [1, 62, 1], '--radius': [0.01, 1000, 'any'], '--target-distance': [0.01, 1000, 'any'],
  '--cys-ss-pka': [-100, 100, 'any'], '--cys-disulfide-pka': [-100, 100, 'any'],
}
const textRules: Record<string, RegExp> = {
  '--name': /^[A-Z][A-Z0-9]{0,2}$/,
  '--assembly': /^(?:all|[1-9]\d{0,5})$/,
  '--chain-scheme': /^[A-Za-z0-9_]:(seqres|kabat|chothia|imgt|martin|eu|aho)$/,
  '--cap-chain': /^[A-Za-z0-9_]$/,
  '--mutate': /^[A-Za-z0-9_]:-?\d{1,4}[A-Za-z]?:[A-Za-z]{1,3}$/,
  '--smiles': /^[A-Za-z0-9]{1,3}=[^\s,]+$/,
  '--clash-cutoff': /^\d*\.?\d+,\d*\.?\d+$/,
  '--scope-residue': /^[A-Za-z0-9_]:-?\d{1,4}(:[A-Za-z0-9])?$/,
  '--scope-boundary': /^[A-Za-z0-9_]:-?\d{1,4}(:[A-Za-z0-9])?,[A-Za-z0-9_]:-?\d{1,4}(:[A-Za-z0-9])?$/,
  '--ss': /^[A-Za-z0-9_]:-?\d{1,4}:[A-Za-z0-9_]:-?\d{1,4}$/,
  '--his': /^[A-Za-z0-9_]:-?\d{1,4}:(HIE|HID|HIP)$/,
  '--protonate': /^(all|[A-Za-z0-9_]:-?\d{1,4}(:[A-Za-z]{3,4})?(,[A-Za-z0-9_]:-?\d{1,4}(:[A-Za-z]{3,4})?)*)$/,
  '--anchor': /^[A-Za-z0-9_]:-?\d{1,4}:[A-Za-z0-9]+$/,
  '--align': /^[A-Za-z0-9_]:[A-Za-z0-9_]$/,
}

export const demoCommands = commands(false, false)
export const fullCommands = () => commands(true, modellerReady())

function isArtifact(file: unknown, extensions = /\.pdb$/i): file is string {
  return typeof file === 'string' && extensions.test(file) && !/[\\:\0\r\n]/.test(file)
    && file.split('/').every(part => part && part !== '.' && part !== '..')
}

function demoRequest(request: ManagedJobRequest, deny: () => never, full: boolean): ManagedJobRequest {
  const command = (full ? fullCommands() : demoCommands).find(c => c.name === request.command)
  if (!command || ['atom-names', 'altlocs'].includes(command.name)) return deny()
  const dest = command.inputs[0]?.dest
  const listing = full && command.name === 'msa' && request.values?.['--list-engines'] === true
  const file = dest && !listing ? request.inputs?.[dest] ?? request.inputFile : undefined
  const extensions = command.name === 'msa' ? /\.(fa|faa|fasta)$/i
    : command.name === 'parametrize' ? /\.(pdb|cif|mmcif|mol2|sdf)$/i : /\.(pdb|cif|mmcif)$/i
  const valid = isArtifact(file, full ? extensions : undefined)
  if (Object.keys(request.inputs ?? {}).some(key => key !== dest)
      || (dest && !listing && (!valid || (request.inputFile && request.inputFile !== file)))) return deny()
  const values: Record<string, string | number | boolean | string[]> = { ...demoDefaults.get(command.name) }
  if (full) {
    delete values['--protassign']
    delete values['--no-protassign']
    if (modellerReady()) delete values['--skip-model']
    if (command.name === 'parametrize') values['--name'] = 'LIG'
  }
  for (const [key, value] of Object.entries(request.values ?? {})) {
    const field = command.flags.find(f => f.flag === key)
    if (!field) return deny()
    if (value === '' || value === null || (Array.isArray(value) && !value.length)) continue
    if (field.type === 'bool' && typeof value === 'boolean') values[key] = value
    else if (full && key === '--template' && Array.isArray(value) && value.length <= 32 &&
      value.every(item => isArtifact(item, /\.(pdb|cif|mmcif)$/i))) values[key] = value
    else if (full && key === '--addon' && Array.isArray(value) && value.length <= 3 &&
      value.every(item => field.options?.includes(item))) values[key] = value
    else if (field.type === 'select' && typeof value === 'string' && field.options?.includes(value)) values[key] = value
    else if (key === '--ph' && typeof value === 'number' && value >= 0 && value <= 14) values[key] = value
    else if (key === '--net-charge' && Number.isInteger(value) && Math.abs(value) <= 10) values[key] = value
    else if (['--max-iter', '--obminimize-steps'].includes(key) && Number.isInteger(value) && value >= 1 && value <= 1000) values[key] = value
    else if (['--restraint-k', '--weak-k'].includes(key) && Number.isFinite(value) && value >= 0) values[key] = value
    else if (full && Object.hasOwn(bounds, key) && typeof value === 'number') {
      const [min, max, step] = bounds[key]
      if (!Number.isFinite(value) || value < min || value > max || (step === 1 && !Number.isInteger(value))) return deny()
      values[key] = value
    } else if (full && Object.hasOwn(textRules, key) && typeof value === 'string' && value.length <= 2048) {
      const items = field.repeatable ? value.split(key === '--scope-boundary' ? ';' : ',') : [value]
      if (!items.every(item => textRules[key].test(item.trim()))) return deny()
      values[key] = value.trim()
    } else if (field.type === 'artifact' && !field.repeatable && isArtifact(value, key === '--dat' ? /\.dat$/i :
      key === '--fasta' ? /\.(fa|faa|fasta)$/i : undefined)) values[key] = value
    else if (typeof value === 'string' && value.length <= 512 && (
      (key === '--bond' && /^[A-Za-z0-9]:-?\d+[A-Za-z]?:[A-Za-z0-9]+ +[A-Za-z0-9]:-?\d+[A-Za-z]?:[A-Za-z0-9]+$/.test(value))
      || (key === '--keep' && value.split(',').every(item => /^[A-Za-z0-9]:\d{1,4}(-\d{1,4})?$/.test(item.trim())))
      || (key === '--select' && value.split(',').every(item => /^[A-Za-z0-9](:([A-Za-z0-9]{1,4}|\d{1,4}-\d{1,4}))?$/.test(item.trim())))
    )) values[key] = value
    else return deny()
  }
  if (command.flags.some(f => f.required && !Object.hasOwn(values, f.flag))) return deny()
  if (request.fastaContent && values['--fasta']) return deny()
  if (command.name === 'transplant' && !values['--graft'] && !values['--select']) return deny()
  if (command.name === 'parametrize' && values['--charge-method'] === 'resp') values['--qm-engine'] = 'pyscf'
  return { workspaceId: request.workspaceId, command: command.name, ...(typeof file === 'string' && { inputFile: file }),
    ...(request.fastaContent && { fastaContent: request.fastaContent }), values }
}

/** Strip inert UI defaults. Only the canonical result may reach argv construction. */
export function pilotRequest(request: ManagedJobRequest, profile: ServerProfile = 'oneq-pilot'): ManagedJobRequest {
  const deny = (): never => {
    throw Object.assign(new Error(`Operation or parameters unavailable in ${profile}`), {
      statusCode: 422, code: 'PILOT_OPERATION_DENIED',
    })
  }
  if (request.workflow !== undefined || (request.fastaContent && !(profile === 'oneq-full' && request.command === 'model'
    && modellerReady() && typeof request.fastaContent === 'string' && request.fastaContent.length <= 65536))) return deny()
  if (profile !== 'oneq-pilot') return demoRequest(request, deny, profile === 'oneq-full')
  const command = COMMANDS.find(c => c.name === request.command)
  const allowed = choices.get(request.command)
  if (!command || !allowed) return deny()
  const file = request.inputs?.input ?? request.inputFile
  if (!isArtifact(file)
      || (request.inputFile && request.inputFile !== file)
      || Object.keys(request.inputs ?? {}).some(key => key !== 'input')) return deny()
  const values: Record<string, string> = {}
  for (const [key, value] of Object.entries(request.values ?? {})) {
    const field = command.flags.find(f => f.flag === key)
    if (!field) return deny()
    if (value === '' || value === field.default || (Array.isArray(field.default)
        && !field.default.length && Array.isArray(value) && !value.length)) continue
    if (!Object.hasOwn(allowed, key) || typeof value !== 'string' || !allowed[key].includes(value)) return deny()
    values[key] = value
  }
  return { workspaceId: request.workspaceId, command: command.name, inputFile: file, values }
}

export function temporaryStorage(profile: ServerProfile | undefined, root: string): boolean {
  return profile === 'oneq-demo' || (profile === 'oneq-full' && root === DEMO_ROOT)
}

export function assertPilotMount(root: string, profile: 'oneq-pilot' | 'oneq-full' = 'oneq-pilot'): void {
  // Linux container contract: an exact mount, including bind mounts on the same device.
  if (profile === 'oneq-full' && root !== '/data') {
    throw new Error(`oneq-full requires DVBFIXER_GUI_DATA_DIR=/data or ${DEMO_ROOT}`)
  }
  if (root !== '/data' && root !== '/data/dvbfixer') {
    throw new Error('oneq-pilot requires DVBFIXER_GUI_DATA_DIR to match a mount at /data or /data/dvbfixer')
  }
  const mounts = fs.readFileSync('/proc/self/mountinfo', 'utf8').split('\n').map(row => row.split(' ')[4])
  if (!mounts.includes(root) || fs.realpathSync(root) !== root) {
    const other = root === '/data' ? '/data/dvbfixer' : '/data'
    const hint = mounts.includes(other) ? `; found ${other}, check DVBFIXER_GUI_DATA_DIR` : ''
    throw new Error(`${profile} requires a dedicated mount at ${root}${hint}`)
  }
  probeStorage(root, profile)
}

export function prepareDemoStorage(root: string, profile: 'oneq-demo' | 'oneq-full' = 'oneq-demo'): void {
  if (root !== DEMO_ROOT || fs.realpathSync('/tmp') !== '/tmp') {
    throw new Error(`${profile} requires a private directory at ${DEMO_ROOT}`)
  }
  try {
    fs.mkdirSync(root, { mode: 0o700 })
  } catch (error) {
    if ((error as NodeJS.ErrnoException).code !== 'EEXIST') throw error
  }
  const stat = fs.lstatSync(root)
  if (!stat.isDirectory() || stat.uid !== process.getuid?.() || (stat.mode & 0o077) !== 0) {
    throw new Error(`${profile} requires ${DEMO_ROOT} owned by the service user with mode 0700`)
  }
  probeStorage(root, profile)
}

function probeStorage(root: string, profile: ServerProfile): void {
  let probe: string | undefined
  try {
    probe = fs.mkdtempSync(path.join(root, '.startup-'))
    fs.writeFileSync(path.join(probe, 'check'), 'ok', { flag: 'wx' })
    fs.renameSync(path.join(probe, 'check'), path.join(probe, 'ready'))
    if (fs.readFileSync(path.join(probe, 'ready'), 'utf8') !== 'ok') throw new Error('Storage readback failed')
  } catch (error) {
    const stat = fs.statSync(root)
    throw new Error(`${profile} cannot write to ${root}: uid=${process.getuid?.()} gid=${process.getgid?.()} ` +
      `owner=${stat.uid}:${stat.gid} mode=${(stat.mode & 0o7777).toString(8)}`, { cause: error })
  } finally {
    if (probe) fs.rmSync(probe, { recursive: true })
  }
}
