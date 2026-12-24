import { describe, expect, it } from 'vitest'
import { alignSequences, trimmedIdentity } from './alignment'

describe('pairwise affine alignment', () => {
  it.each([
    ['', '', 0],
    ['--', 'WQ', -12],
    ['WQ', '--', -12],
    ['WQA', '---', -13],
  ] as const)('handles empty sides: %s vs %s', (alignedA, alignedB, score) => {
    expect(alignSequences(alignedA.replaceAll('-', ''), alignedB.replaceAll('-', ''))).toEqual({
      alignedA, alignedB, annotation: ' '.repeat(alignedA.length),
      score, identity: 0, similarity: 0, length: alignedA.length,
    })
  })

  it.each([
    ['-AAA', 'AAAA'],
    ['AAAA', '-AAA'],
  ])('preserves tied traceback for %s vs %s', (alignedA, alignedB) => {
    const result = alignSequences(alignedA.replace('-', ''), alignedB.replace('-', ''))
    expect(result).toEqual({
      alignedA, alignedB, annotation: ' |||', score: 1, identity: 3, similarity: 3, length: 4,
    })
    expect(trimmedIdentity(result)).toEqual({ matches: 3, length: 3, identity: 1 })
  })

  it.each([
    ['AAQQQQAA', 'AA----AA'],
    ['AA----AA', 'AAQQQQAA'],
  ])('extends internal gaps with fractional costs: %s vs %s', (alignedA, alignedB) => {
    const result = alignSequences(alignedA.replace('----', ''), alignedB.replace('----', ''), -1.5, -0.25)
    expect(result).toEqual({
      alignedA, alignedB, annotation: '||    ||', score: 13.75, identity: 4, similarity: 4, length: 8,
    })
    expect(trimmedIdentity(result).identity).toBe(0.5)
  })

  it('retains substitution annotations and unknown residue scoring', () => {
    expect(alignSequences('?ZX*', 'XBB*')).toEqual({
      alignedA: '?ZX*', alignedB: 'XBB*', annotation: ' : |',
      score: 0, identity: 1, similarity: 2, length: 4,
    })
    expect(alignSequences('PAWHEAE', 'HEAGAWGHEE')).toEqual({
      alignedA: '---PAWHEAE', alignedB: 'HEAGAWGHEE', annotation: '    || . |',
      score: 2, identity: 3, similarity: 3, length: 10,
    })
  })
})
