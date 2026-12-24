import { alignSequences } from './alignment'

export interface AlignmentInput {
  seqA: string
  seqB: string
}

export type AlignmentReply =
  | { alignment: ReturnType<typeof alignSequences>; error?: never }
  | { error: string; alignment?: never }

self.onmessage = ({ data }: MessageEvent<AlignmentInput>) => {
  let reply: AlignmentReply
  try {
    reply = { alignment: alignSequences(data.seqA, data.seqB) }
  } catch (error) {
    reply = { error: String(error) }
  }
  self.postMessage(reply)
}
