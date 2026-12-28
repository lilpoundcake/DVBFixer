import { diffusionSeeds } from './diffusion-seeds'

/** Reconcile both arrival orders: a saved workspace or the server schema can load first. */
export function formValues(commands: { name: string; flags: { flag: string; default?: unknown }[] }[],
  saved: Record<string, Record<string, unknown>>) {
  if (!commands.length) return saved
  return Object.fromEntries(commands.map(command => {
    const stored = saved[command.name] ?? {}
    const fields = command.flags.map(field => [field.flag, stored[field.flag] ?? field.default] as const)
    return [command.name, Object.fromEntries(fields.filter(([, value]) => value !== undefined))]
  }))
}

/** Filter inactive form controls; CLI remains authoritative for option validation. */
export function workflowOptionActive(command: string, flag: string, values: Record<string, unknown>): boolean {
  if (command !== 'model' && command !== 'zbs') return true
  const diffusion = values[command === 'model' ? '--backend' : '--model-backend'] === 'diffusion'
  if (flag === '--diffusion-context') return diffusion && values['--diffusion-model'] === 'protenix'
  if (flag.startsWith('--diffusion-')) return diffusion
  const modeller = new Set(['--num-models', '--num-loops', '--num-output', '--modeller-workers', '--md-level', '--pin-input', '--no-pin-input'])
  if (diffusion && modeller.has(flag)) return false
  if (command === 'zbs' && diffusion && flag === '--skip-model') return false
  if (command === 'model' && diffusion && ['--number-from-1', '--keep-water', '--no-infer-conect', '--keep-workdir'].includes(flag)) return false
  return true
}

export function workflowValues(command: string, values: Record<string, unknown>): Record<string, unknown> {
  const active = Object.fromEntries(Object.entries(values).filter(([flag, value]) =>
    workflowOptionActive(command, flag, values) && !(flag === '--diffusion-context' && value === 'none')))
  if ('--diffusion-seed' in active) active['--diffusion-seed'] = diffusionSeeds(active['--diffusion-seed'])
  return active
}
