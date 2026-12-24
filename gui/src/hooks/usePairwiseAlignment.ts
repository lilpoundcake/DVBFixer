import { useEffect, useMemo, useState } from 'react'
import { alignSequences } from '../lib/alignment'
import type { AlignmentInput, AlignmentReply } from '../lib/alignment.worker'

// Avoid worker startup and a pending render for short chains.
const WORKER_CELLS = 250_000

// One worker per pair: terminate() interrupts the synchronous DP loop immediately.
export function startAlignment(input: AlignmentInput, publish: (reply: AlignmentReply) => void) {
  let active = true
  let worker: Worker | undefined
  let timer: ReturnType<typeof setTimeout> | undefined

  function cancel() {
    active = false
    worker?.terminate()
    worker = undefined
    clearTimeout(timer)
  }

  function finish(reply: AlignmentReply) {
    if (!active) return
    cancel()
    publish(reply)
  }

  // Unsupported workers, blocked scripts and transport failures retain the
  // old computation. Defer it so cleanup can still cancel a queued fallback.
  function fallback() {
    if (!active || timer !== undefined) return
    worker?.terminate()
    worker = undefined
    timer = setTimeout(() => {
      let alignment
      try {
        alignment = alignSequences(input.seqA, input.seqB)
      } catch (error) {
        finish({ error: String(error) })
        return
      }
      finish({ alignment })
    }, 0)
  }

  try {
    worker = new Worker(new URL('../lib/alignment.worker.ts', import.meta.url), { type: 'module' })
    worker.onmessage = ({ data }: MessageEvent<AlignmentReply>) => finish(data)
    worker.onerror = event => {
      event.preventDefault()
      fallback()
    }
    worker.onmessageerror = fallback
    worker.postMessage(input)
  } catch {
    fallback()
  }
  return cancel
}

export function usePairwiseAlignment(seqA: string, seqB: string) {
  const input = useMemo(() => seqA && seqB ? { seqA, seqB } : null, [seqA, seqB])
  const background = input && seqA.length * seqB.length >= WORKER_CELLS ? input : null
  const inline = useMemo(() => input && !background
    ? alignSequences(input.seqA, input.seqB) : null, [input, background])
  const [completed, setCompleted] = useState<{ input: AlignmentInput; reply: AlignmentReply }>()

  useEffect(() => {
    if (background) {
      return startAlignment(background, reply => setCompleted({ input: background, reply }))
    }
  }, [background])

  // Guard the render before effect cleanup too, including a rapid A → B → A.
  const reply = background && completed?.input === background ? completed.reply : undefined
  return { alignment: inline ?? reply?.alignment, pending: !!background && !reply, error: reply?.error }
}
