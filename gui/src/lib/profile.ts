export type ServerProfile = 'oneq-demo' | 'oneq-full'

// Stable public error code (ADR 0009), independent of the server profile.
export const ONEQ_OPERATION_DENIED = 'PILOT_OPERATION_DENIED'

export function parseServerProfile(value: unknown): ServerProfile | undefined {
  if (value === undefined || value === 'oneq-demo' || value === 'oneq-full') return value
  throw new Error('Unknown DVBFIXER_SERVER_PROFILE')
}

export function healthProfile(health: { profile?: unknown, cpu?: unknown, restricted?: boolean, temporaryStorage?: boolean }) {
  const profile = parseServerProfile(health.profile)
  if (profile) return profile
  if (health.cpu) return 'oneq-full'
  if (!health.restricted) return undefined
  if (health.temporaryStorage === true) return 'oneq-demo'
  throw new Error('Unsupported restricted server profile')
}

export function capabilities(profile?: ServerProfile) {
  parseServerProfile(profile)
  const full = !profile || profile === 'oneq-full'
  return {
    attachments: full, fetchPdb: full, trash: full, homology: full,
    altlocs: true, reveal: !profile, diffusion: !profile,
  }
}

const structure = /\.(pdb|cif|mmcif)$/i
const fasta = /\.(fa|faa|fasta)$/i
export function templateFile(spec: string) {
  return spec.replace(/:[A-Za-z0-9]$/, '')
}

export function inputFormat(command: string, dest: string): RegExp {
  if (dest === '--fasta' || dest === 'fasta' || command === 'msa' && dest === 'input') return fasta
  if (dest === '--dat') return /\.dat$/i
  if (dest === '--variant-overrides') return /\.json$/i
  if (dest === '--ccd-cif') return /\.cif$/i
  if (dest === '--structure') return /\.pdb$/i
  if (dest === '--alignment') return /\.(ali|pir|aln|fa|faa|fasta)$/i
  if (dest === '--gaussian-log') return /\.(log|out)$/i
  if (dest === 'trajectory') return /\.(xtc|trr|dcd)$/i
  if (dest === 'topology') return /\.(tpr|pdb|gro)$/i
  if (command === 'parametrize') return /\.(pdb|cif|mmcif|mol2|sdf)$/i
  if (command === 'reconstruct-component') return /\.pdb$/i
  return structure
}
