import { alignSequences } from './alignment'

interface TemplateSlot { id: string; targetChain: string; file: string }
interface OrderedRow { kind: 'target' | 'template'; templateId?: string }

/** Swap adjacent entries within one target, leaving other chains in their original slots. */
export function moveTemplate<T extends TemplateSlot>(templates: T[], id: string, direction: -1 | 1) {
  const from = templates.findIndex(item => item.id === id)
  if (from < 0) return null
  let to = from + direction
  while (templates[to] && templates[to].targetChain !== templates[from].targetChain) to += direction
  if (!templates[to]) return null
  const next = templates.slice()
  next[from] = templates[to]
  next[to] = templates[from]
  if (next[0].file !== templates[0].file) {
    const covered = new Set(next.filter(item => item.file === next[0].file).map(item => item.targetChain))
    if (next.some(item => !covered.has(item.targetChain))) return 'incompatible'
  }
  return next
}

/** The model reads priority from row order. Keep masks and edited sequences keyed by ID. */
export function orderAlignmentGroups<G extends { rows: OrderedRow[] }>(groups: G[], templates: TemplateSlot[]): G[] {
  const order = new Map(templates.map((item, index) => [item.id, index]))
  const rank = (row: OrderedRow) => row.kind === 'target' ? -1 : order.get(row.templateId ?? '') ?? templates.length
  return groups.map(group => ({ ...group, rows: [...group.rows].sort((a, b) => rank(a) - rank(b)) }))
}

/** Parse editable target FASTA into chain-id to ungapped sequence mappings. */
export function targetSequences(fasta: string): Record<string, string> {
  const records: Record<string, string> = {}
  let id = ''
  for (const raw of fasta.split(/\r?\n/)) {
    const line = raw.trim()
    if (!line) continue
    if (line.startsWith('>')) {
      id = line.slice(1).trim().split(/\s+/)[0] || ''
      if (id && records[id] === undefined) records[id] = ''
    } else if (id) {
      records[id] += line.replace(/[\s\-*?]/g, '').toUpperCase()
    }
  }
  return records
}

/** Global pairwise identity percentage, matching the Alignment panel metric. */
export function pairwiseIdentityPercent(target: string, template: string): number | null {
  if (!target || !template) return null
  const alignment = alignSequences(target, template)
  return alignment.length ? alignment.identity / alignment.length * 100 : null
}

export function chainIdentityLabel(
  id: string,
  length: number,
  target: string,
  template: string,
): string {
  const identity = pairwiseIdentityPercent(target, template)
  return `${id} · ${length} aa · ${identity === null ? '— identity' : `${identity.toFixed(1)}% identity`}`
}

export function bestMatchingChainId(
  chains: Array<{ id: string; sequence: string }>,
  target: string,
  current = '',
): string {
  if (!chains.length) return ''
  if (!target) return chains.some(chain => chain.id === current) ? current : chains[0].id
  let best = chains[0]
  let bestIdentity = pairwiseIdentityPercent(target, best.sequence) ?? -1
  for (const chain of chains.slice(1)) {
    const identity = pairwiseIdentityPercent(target, chain.sequence) ?? -1
    if (identity > bestIdentity) {
      best = chain
      bestIdentity = identity
    }
  }
  return best.id
}
