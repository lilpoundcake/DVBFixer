import { describe, expect, it } from 'vitest'
import { bestMatchingChainId, chainIdentityLabel, moveTemplate, orderAlignmentGroups, pairwiseIdentityPercent, targetSequences } from './homology-templates'

describe('template priority', () => {
  const templates = [
    { id: 'a', file: 'one', targetChain: 'H' },
    { id: 'b', file: 'one', targetChain: 'h' },
    { id: 'c', file: 'two', targetChain: 'H' },
    { id: 'd', file: 'two', targetChain: 'h' },
  ]

  it('moves within the same target, retaining edited gaps and masks by ID', () => {
    const next = moveTemplate(templates, 'c', -1)
    if (!Array.isArray(next)) throw new Error('Expected a valid move')
    expect(next.map(t => t.id)).toEqual(['c', 'b', 'a', 'd'])
    expect(moveTemplate(next, 'c', 1)).toEqual(templates)
    const rows = [
      { kind: 'target' as const, sequence: 'ABC' },
      { kind: 'template' as const, templateId: 'a', sequence: 'A-C' },
      { kind: 'template' as const, templateId: 'c', sequence: '-BC' },
    ]
    const group = { rows, masks: { a: [{ start: 2, end: 3 }] }, maskModes: { a: 'ranges', c: 'all' } }
    expect(orderAlignmentGroups([group], next)).toEqual([{ ...group, rows: [rows[0], rows[2], rows[1]] }])
    expect(rows[1].templateId).toBe('a')
  })

  it('stops at chain boundaries and requires a shared first structure', () => {
    expect(moveTemplate(templates, 'b', -1)).toBeNull()
    expect(moveTemplate(templates, 'c', 1)).toBeNull()
    expect(moveTemplate(templates.slice(0, 3), 'a', 1)).toBe('incompatible')
  })
})

describe('homology template helpers', () => {
  it('parses target chains and removes alignment/stop markers', () => {
    expect(targetSequences('>A target\nAC-D*\n>B\nGG?\n')).toEqual({ A: 'ACD', B: 'GG' })
  })

  it('computes global pairwise identity percentages', () => {
    expect(pairwiseIdentityPercent('ACDE', 'ACDE')).toBe(100)
    expect(pairwiseIdentityPercent('ACDE', 'ACDF')).toBe(75)
    expect(pairwiseIdentityPercent('ACDE', 'ACD')).toBe(75)
    expect(pairwiseIdentityPercent('', 'ACD')).toBeNull()
  })

  it('formats available and unavailable chain identities', () => {
    expect(chainIdentityLabel('A', 4, 'ACDE', 'ACDF')).toBe('A · 4 aa · 75.0% identity')
    expect(chainIdentityLabel('B', 3, '', 'ACD')).toBe('B · 3 aa · — identity')
  })

  it('selects the template chain with the highest target identity', () => {
    const chains = [{ id: 'A', sequence: 'AAAA' }, { id: 'B', sequence: 'ACDE' }]
    expect(bestMatchingChainId(chains, 'ACDF')).toBe('B')
    expect(bestMatchingChainId(chains, '', 'B')).toBe('B')
  })
})
