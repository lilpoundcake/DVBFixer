export interface InteractionRow {
  type: number // Mol* InteractionType or custom negative
  typeLabel: string
  chainA: string
  resA: string
  seqIdA: number
  chainB: string
  resB: string
  seqIdB: number
}

export function summarizeInteractions(rows: readonly InteractionRow[]) {
  const chains = new Set<string>()
  const typeCounts = new Map<number, number>()
  for (const row of rows) {
    chains.add(row.chainA)
    chains.add(row.chainB)
    typeCounts.set(row.type, (typeCounts.get(row.type) ?? 0) + 1)
  }
  return { sortedChains: Array.from(chains).sort(), typeCounts }
}

// Partner totals describe the whole interface, independent of the table filters.
export function interactionPartners(rows: readonly InteractionRow[], focus: string | null) {
  if (!focus) return null
  const counts = new Map<string, number>()
  for (const { chainA, chainB } of rows) {
    if (chainA === chainB || (chainA !== focus && chainB !== focus)) continue
    const partner = chainA === focus ? chainB : chainA
    counts.set(partner, (counts.get(partner) ?? 0) + 1)
  }
  return Array.from(counts.entries()).sort((a, b) => b[1] - a[1])
}

export function filterInteractions(
  rows: readonly InteractionRow[], types: ReadonlySet<number>,
  a: string, b: string, focus: string | null,
) {
  return rows.filter(r => {
    if (!types.has(r.type)) return false
    if (focus && r.chainA !== focus && r.chainB !== focus) return false
    return ((!a || r.chainA === a) && (!b || r.chainB === b))
      || ((!a || r.chainB === a) && (!b || r.chainA === b))
  })
}
