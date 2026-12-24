import { describe, expect, it } from 'vitest'
import { alignmentColumnsForResidues, alignmentColumnsToSpans, comparisonToReference, consensusFor, maskColumns, paintColumns, updateColumnSelection } from './homology-alignment'

describe('homology alignment consensus', () => {
  it('uses Clustal identity, strong, weak, gap, and mismatch marks', () => {
    expect(consensusFor([
      { sequence: 'ANCSG' },
      { sequence: 'AQAG-' },
    ])).toBe('*:.. ')
  })

  it('marks differences independently against the target row', () => {
    expect(comparisonToReference('ANCSG', 'AQWG-')).toBe('*:×. ')
    expect(comparisonToReference('ANCSG', 'ANCWG')).toBe('***×*')
  })

  it('extends from the newest additive anchor without clearing old ranges', () => {
    const firstRange = updateColumnSelection([1], 'ABCDEFG', 3, 1, 'extend')
    const withSecondAnchor = updateColumnSelection(firstRange, 'ABCDEFG', 6, 6, 'toggle')
    expect(updateColumnSelection(withSecondAnchor, 'ABCDEFG', 5, 6, 'extend')).toEqual([1, 2, 3, 5, 6])
  })

  it('paints from the saved mask, skipping gaps and allowing reversal and deselection', () => {
    const sequence = 'AC-DE'
    const original = maskColumns(sequence, [{ start: 0, end: 1 }])
    expect([...maskColumns(sequence)]).toEqual([0, 1, 3, 4])
    expect([...maskColumns(sequence, [], 'none')]).toEqual([])
    expect(paintColumns(sequence, original, 4, 1, 0, false, false)).toEqual([1, 3, 4])
    expect(paintColumns(sequence, original, 4, 3, 0, false, true)).toEqual([0, 3, 4])
    expect(paintColumns(sequence, original, 0, 0, 0, false, true)).toEqual([])
    expect(paintColumns(sequence, original, 3, 3, 0, true, false)).toEqual([0, 1, 3])
  })

  it('converts painted columns into modeling spans', () => {
    expect(alignmentColumnsToSpans([5, 1, 2, 5, 7])).toEqual([
      { start: 1, end: 3 },
      { start: 5, end: 6 },
      { start: 7, end: 8 },
    ])
    expect(alignmentColumnsToSpans([])).toEqual([])
  })

  it('maps 3D residue ordinals to gapped alignment columns', () => {
    expect(alignmentColumnsForResidues('A-CD-E', new Set([2, 4]))).toEqual([2, 5])
    expect(alignmentColumnsForResidues('A-CD-E', new Set())).toEqual([])
  })
})
