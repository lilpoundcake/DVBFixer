import { createElement } from 'react'
import { renderToStaticMarkup } from 'react-dom/server'
import { afterEach, describe, expect, it, vi } from 'vitest'
import { alignSequences } from '../lib/alignment'
import { startAlignment, usePairwiseAlignment } from './usePairwiseAlignment'

const pair = { seqA: 'ARNDX', seqB: 'ANEX' }

function probe(seqA: string, seqB: string) {
  function Probe() {
    const { pending, alignment } = usePairwiseAlignment(seqA, seqB)
    return pending ? 'pending' : alignment?.alignedA ?? 'empty'
  }
  return renderToStaticMarkup(createElement(Probe))
}

class TestWorker {
  static current: TestWorker
  constructor() { TestWorker.current = this }
  postMessage = vi.fn()
  terminate = vi.fn()
  onmessage!: (event: { data: unknown }) => void
  onerror!: (event: { preventDefault: () => void }) => void
  onmessageerror!: () => void
}

describe('pairwise alignment scheduling', () => {
  afterEach(() => {
    vi.unstubAllGlobals()
    vi.useRealTimers()
  })

  it('renders short pairs immediately and defers expensive pairs by product', () => {
    expect(probe('', 'AAA')).toBe('empty')
    expect(probe(pair.seqA, pair.seqB)).toBe(alignSequences(pair.seqA, pair.seqB).alignedA)
    expect(probe('A'.repeat(1000), 'A'.repeat(249))).toBe('A'.repeat(1000))
    expect(probe('A'.repeat(500), 'A'.repeat(500))).toBe('pending')
  })

  it('terminates superseded work and ignores queued messages and errors', () => {
    vi.stubGlobal('Worker', TestWorker)
    vi.useFakeTimers()
    const publish = vi.fn()
    const cancel = startAlignment(pair, publish)
    const old = TestWorker.current
    expect(old.postMessage).toHaveBeenCalledWith(pair)
    cancel()
    expect(old.terminate).toHaveBeenCalledOnce()
    startAlignment({ ...pair, seqB: 'XXX' }, publish)
    const current = TestWorker.current
    const data = { alignment: alignSequences(pair.seqA, 'XXX') }
    current.onmessage({ data })
    old.onmessage({ data: { error: 'late' } })
    old.onmessageerror()
    vi.runAllTimers()
    expect(current.terminate).toHaveBeenCalledOnce()
    expect(publish.mock.calls).toEqual([[data]])
  })

  it('reports computation errors without rerunning the failed alignment', () => {
    vi.stubGlobal('Worker', TestWorker)
    const publish = vi.fn()
    startAlignment(pair, publish)
    TestWorker.current.onmessage({ data: { error: 'allocation failed' } })
    expect(publish.mock.calls).toEqual([[{ error: 'allocation failed' }]])
    expect(TestWorker.current.terminate).toHaveBeenCalledOnce()
  })

  it('falls back once on script failure and can cancel an unavailable-worker fallback', () => {
    vi.useFakeTimers()
    const publish = vi.fn()
    vi.stubGlobal('Worker', undefined)
    const cancel = startAlignment(pair, publish)
    cancel()
    vi.runAllTimers()
    expect(publish).not.toHaveBeenCalled()
    vi.stubGlobal('Worker', TestWorker)
    startAlignment(pair, publish)
    TestWorker.current.onerror({ preventDefault: vi.fn() })
    TestWorker.current.onmessageerror()
    vi.runAllTimers()
    expect(TestWorker.current.terminate).toHaveBeenCalledOnce()
    expect(publish.mock.calls).toEqual([[{ alignment: alignSequences(pair.seqA, pair.seqB) }]])
  })
})
