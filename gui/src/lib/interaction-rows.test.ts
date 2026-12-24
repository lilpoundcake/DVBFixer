import { expect, it } from 'vitest'
import { filterInteractions, interactionPartners, summarizeInteractions, type InteractionRow } from './interaction-rows'

function contact(chainA: string, chainB: string, type: number): InteractionRow {
  return { chainA, chainB, type, typeLabel: String(type), resA: 'CYS', seqIdA: 7, resB: 'CYS', seqIdB: 8 }
}

const rows = [
  contact('d', 'D', -1), contact('D', 'D', 1), contact('B', 'D', 1),
  contact('D', 'd', 1), contact('B', 'd', -2), contact('D', 'A', -2),
]
const types = new Set([-1, -2, 1])

it('retains the original row objects and order across reversed and wildcard chain filters', () => {
  const pair = filterInteractions(rows, types, 'D', 'd', null)
  expect(pair).toHaveLength(2)
  expect(pair[0]).toBe(rows[0])
  expect(pair[1]).toBe(rows[3])
  expect(filterInteractions(rows, types, '', 'd', null)).toEqual([rows[0], rows[3], rows[4]])
  expect(filterInteractions(rows, types, 'D', 'D', null)).toEqual([rows[1]])
})

it('intersects type, pair and case-sensitive focus without dropping same-chain contacts', () => {
  expect(filterInteractions(rows, new Set([1]), '', '', 'D')).toEqual(rows.slice(1, 4))
  expect(filterInteractions(rows, types, 'B', '', 'd')).toEqual([rows[4]])
  expect(filterInteractions(rows, types, 'B', 'D', 'd')).toEqual([])
  expect(filterInteractions(rows, new Set(), '', '', null)).toEqual([])
})

it('counts all types in encounter order and both endpoints independently of visible rows', () => {
  const summary = summarizeInteractions(rows)
  expect(summary.sortedChains).toEqual(['A', 'B', 'D', 'd'])
  expect([...summary.typeCounts]).toEqual([[-1, 1], [1, 3], [-2, 2]])
  expect(interactionPartners(rows, 'D')).toEqual([['d', 2], ['B', 1], ['A', 1]])
  expect(interactionPartners(rows, null)).toBeNull()
  expect(interactionPartners([], 'D')).toEqual([])
  expect(summarizeInteractions([])).toEqual({ sortedChains: [], typeCounts: new Map() })
})
