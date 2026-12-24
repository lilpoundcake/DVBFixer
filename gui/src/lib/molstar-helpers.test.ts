import { describe, expect, it } from 'vitest'
import { parsePDB } from 'molstar/lib/mol-io/reader/pdb/parser'
import { trajectoryFromPDB } from 'molstar/lib/mol-model-formats/structure/pdb'
import { Structure } from 'molstar/lib/mol-model/structure'
import { extractChains } from './molstar-helpers'

async function extract(compId: (i: number) => string) {
  const parsed = await parsePDB(`ATOM      1  N   MET D  82      11.000  10.000  10.000  1.00 20.00           N
ATOM      2  CA  MET D  82      12.000  10.000  10.000  1.00 20.00           C
ATOM      3  CA  MET D  83      15.000  10.000  10.000  1.00 20.00           C
ATOM      4  CA  GLY d  82      20.000  10.000  10.000  1.00 20.00           C
END
`).run()
  if (parsed.isError) throw new Error(parsed.message)
  const structure = Structure.ofModel((await trajectoryFromPDB(parsed.result).run()).representative)
  const units = [...structure.units, ...structure.units]
  const sequence = { length: 2, seqId: { value: (i: number) => [82, 84][i] }, compId: { value: compId } }
  const model = { entities: { getEntityIndex: () => 0 }, sequence: { byEntityKey: [{ sequence }] } }
  const structures = [{ cell: { obj: { data: { units, models: [model] } } } }]
  const plugin = { managers: { structure: { hierarchy: { current: { structures } } } } }
  return extractChains(plugin as unknown as Parameters<typeof extractChains>[0])
}

describe('Mol* chain extraction', () => {
  const observed = { seqId: 82, authSeqId: 82, compId: 'MET', present: true }
  const extra = { ...observed, seqId: 83, authSeqId: 83 }

  it('deduplicates across units and merges shared sequence data separately by chain', async () => {
    const gap = { seqId: 84, authSeqId: null, compId: 'ALA', present: false }
    expect(await extract(() => 'ALA')).toEqual([
      { id: 'D', entityId: '1', residues: [observed, extra, gap] },
      { id: 'd', entityId: '2', residues: [{ ...observed, compId: 'GLY' }, gap] },
    ])
  })

  it('retains the complete observed list if sequence lookup fails partway through', async () => {
    expect((await extract(i => {
      if (i === 1) throw new Error('unreadable sequence')
      return 'ALA'
    }))[0].residues).toEqual([observed, extra])
  })
})
