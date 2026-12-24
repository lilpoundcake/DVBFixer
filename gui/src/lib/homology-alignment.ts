export interface ConsensusRow { sequence: string }

export function maskColumns(sequence: string, spans: Array<{ start: number; end: number }> = [],
  mode: 'all' | 'none' | 'ranges' = spans.length ? 'ranges' : 'all') {
  const columns = new Set<number>()
  if (mode === 'none') return columns
  for (const { start, end } of mode === 'all' ? [{ start: 0, end: sequence.length }] : spans) {
    for (let i = Math.max(start, 0); i < Math.min(end, sequence.length); i++) {
      if (sequence[i] !== '-') columns.add(i)
    }
  }
  return columns
}

/** Recalculate from the original mask on every move, including a drag back over itself. */
export function paintColumns(sequence: string, original: Set<number>, start: number, end: number,
  anchor: number, extend: boolean, additive: boolean) {
  if (extend) return updateColumnSelection(original, sequence, end, anchor, 'extend')
  if (additive && original.has(start)) {
    const left = Math.min(start, end)
    const right = Math.max(start, end)
    return [...original].filter(column => column < left || column > right).sort((a, b) => a - b)
  }
  return updateColumnSelection(additive ? original : [], sequence, end, start, 'extend')
}

const STRONG_GROUPS = ['STA', 'NEQK', 'NHQK', 'NDEQ', 'QHRK', 'MILV', 'MILF', 'HY', 'FYW']
const WEAK_GROUPS = ['CSA', 'ATV', 'SAG', 'STNK', 'STPA', 'SGND', 'SNDEQK', 'NDEQHK', 'NEQHRK', 'FVLIM', 'HFY']

/** Clustal-style conservation annotation for a rectangular alignment. */
export function consensusFor(rows: ConsensusRow[]): string {
  const length = rows[0]?.sequence.length || 0
  return Array.from({ length }, (_unused, column) => {
    const values = rows.map(row => row.sequence[column]).filter(value => value && value !== '-')
    if (values.length !== rows.length || !values.length) return ' '
    if (new Set(values).size === 1) return '*'
    if (STRONG_GROUPS.some(group => values.every(value => group.includes(value)))) return ':'
    if (WEAK_GROUPS.some(group => values.every(value => group.includes(value)))) return '.'
    return ' '
  }).join('')
}

/** Per-row comparison against the target/reference alignment. */
export function comparisonToReference(reference: string, sequence: string): string {
  return Array.from({ length: Math.max(reference.length, sequence.length) }, (_unused, column) => {
    const left = reference[column]
    const right = sequence[column]
    if (!left || !right || left === '-' || right === '-') return ' '
    if (left === right) return '*'
    if (STRONG_GROUPS.some(group => group.includes(left) && group.includes(right))) return ':'
    if (WEAK_GROUPS.some(group => group.includes(left) && group.includes(right))) return '.'
    return '×'
  }).join('')
}

export function updateColumnSelection(existing: Iterable<number>, sequence: string,
  column: number, anchor: number, mode: 'replace' | 'toggle' | 'extend'): number[] {
  const selected = new Set(existing)
  if (mode === 'replace') selected.clear()
  if (mode === 'toggle') {
    if (selected.has(column)) selected.delete(column)
    else if (sequence[column] !== '-') selected.add(column)
  } else if (mode === 'replace') {
    if (sequence[column] !== '-') selected.add(column)
  } else {
    for (let index = Math.min(anchor, column); index <= Math.max(anchor, column); index++) {
      if (sequence[index] !== '-') selected.add(index)
    }
  }
  return [...selected].sort((left, right) => left - right)
}

/** Convert selected alignment columns into the compact half-open spans used by model plans. */
export function alignmentColumnsToSpans(columns: Iterable<number>): Array<{ start: number; end: number }> {
  const ordered = [...new Set(columns)].sort((left, right) => left - right)
  const spans: Array<{ start: number; end: number }> = []
  for (const column of ordered) {
    const last = spans[spans.length - 1]
    if (last?.end === column) last.end = column + 1
    else spans.push({ start: column, end: column + 1 })
  }
  return spans
}

/** Map 1-based ungapped residue ordinals from 3D back to alignment columns. */
export function alignmentColumnsForResidues(sequence: string, residueOrdinals: ReadonlySet<number>): number[] {
  const columns: number[] = []
  let ordinal = 0
  for (let column = 0; column < sequence.length; column++) {
    if (sequence[column] === '-') continue
    ordinal++
    if (residueOrdinals.has(ordinal)) columns.push(column)
  }
  return columns
}
