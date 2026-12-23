import fs from 'node:fs'
import path from 'node:path'
import { COMMANDS } from './dvbfixer-spec'
import type { ManagedJobRequest } from './managed-jobs'

export type ServerProfile = 'oneq-pilot' | 'oneq-demo'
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

/** Strip inert UI defaults. Only the canonical result may reach argv construction. */
export function pilotRequest(request: ManagedJobRequest, profile: ServerProfile = 'oneq-pilot'): ManagedJobRequest {
  const deny = (): never => {
    throw Object.assign(new Error(`Operation or parameters unavailable in ${profile}`), {
      statusCode: 422, code: 'PILOT_OPERATION_DENIED',
    })
  }
  const command = COMMANDS.find(c => c.name === request.command)
  const allowed = choices.get(request.command)
  if (!command || !allowed || request.workflow !== undefined || request.fastaContent) return deny()
  const file = request.inputs?.input ?? request.inputFile
  if (typeof file !== 'string' || !/\.pdb$/i.test(file) || /[\\:\0\r\n]/.test(file)
      || file.split('/').some(part => !part || part === '.' || part === '..')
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

export function assertPilotMount(root: string): void {
  // Linux container contract: an exact mount, including bind mounts on the same device.
  if (root !== '/data' && root !== '/data/dvbfixer') {
    throw new Error('oneq-pilot requires DVBFIXER_GUI_DATA_DIR to match a mount at /data or /data/dvbfixer')
  }
  const mounts = fs.readFileSync('/proc/self/mountinfo', 'utf8').split('\n').map(row => row.split(' ')[4])
  if (!mounts.includes(root) || fs.realpathSync(root) !== root) {
    const other = root === '/data' ? '/data/dvbfixer' : '/data'
    const hint = mounts.includes(other) ? `; found ${other}, check DVBFIXER_GUI_DATA_DIR` : ''
    throw new Error(`oneq-pilot requires a dedicated mount at ${root}${hint}`)
  }
  probeStorage(root, 'oneq-pilot')
}

export function prepareDemoStorage(root: string): void {
  if (root !== DEMO_ROOT || fs.realpathSync('/tmp') !== '/tmp') {
    throw new Error(`oneq-demo requires a private directory at ${DEMO_ROOT}`)
  }
  try {
    fs.mkdirSync(root, { mode: 0o700 })
  } catch (error) {
    if ((error as NodeJS.ErrnoException).code !== 'EEXIST') throw error
  }
  const stat = fs.lstatSync(root)
  if (!stat.isDirectory() || stat.uid !== process.getuid?.() || (stat.mode & 0o077) !== 0) {
    throw new Error(`oneq-demo requires ${DEMO_ROOT} owned by the service user with mode 0700`)
  }
  probeStorage(root, 'oneq-demo')
}

function probeStorage(root: string, profile: ServerProfile): void {
  let probe: string | undefined
  try {
    probe = fs.mkdtempSync(path.join(root, '.startup-'))
    fs.writeFileSync(path.join(probe, 'check'), 'ok', { flag: 'wx' })
    fs.renameSync(path.join(probe, 'check'), path.join(probe, 'ready'))
  } catch (error) {
    const stat = fs.statSync(root)
    throw new Error(`${profile} cannot write to ${root}: uid=${process.getuid?.()} gid=${process.getgid?.()} ` +
      `owner=${stat.uid}:${stat.gid} mode=${(stat.mode & 0o7777).toString(8)}`, { cause: error })
  } finally {
    if (probe) fs.rmSync(probe, { recursive: true })
  }
}
