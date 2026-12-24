import { gunzipSync } from 'node:zlib'

function failure(message: string, statusCode = 400) {
  return Object.assign(new Error(message), { statusCode })
}

export async function downloadPdb(request: unknown, limit: number) {
  if (!request || typeof request !== 'object') throw failure('Expected a PDB request')
  const { id, format, assembly } = request as Record<string, unknown>
  if (typeof id !== 'string' || !/^(?:[1-9][a-z0-9]{3}|pdb_[a-z0-9]{8})$/i.test(id)) throw failure('Invalid PDB ID')
  if (format !== 'cif' && format !== 'pdb') throw failure('Invalid structure format')
  if (typeof assembly !== 'number' || !Number.isInteger(assembly) || assembly < 0 || assembly > 9999) throw failure('Invalid assembly number')
  const entry = id.length === 4 ? id.toUpperCase() : id.toLowerCase()
  const name = `${entry}${assembly ? `_assembly${assembly}` : ''}.${format}`
  const remote = !assembly ? name : format === 'cif' ? `${entry}-assembly${assembly}.cif` : `${entry}.pdb${assembly}.gz`
  const url = `https://files.rcsb.org/download/${remote}`
  const signal = AbortSignal.timeout(60000)
  let content: Buffer
  try {
    const response = await fetch(url, { signal, redirect: 'error' })
    if (!response.ok || !response.body) {
      await response.body?.cancel()
      throw failure(response.status === 404 ? 'Entry, assembly or format unavailable at RCSB' : `RCSB HTTP ${response.status}`, response.status === 404 ? 404 : 502)
    }
    const chunks: Uint8Array[] = []
    let size = 0
    for await (const chunk of response.body) {
      size += chunk.length
      if (size > limit) throw failure('Structure exceeds the upload limit', 413)
      chunks.push(chunk)
    }
    content = Buffer.concat(chunks, size)
    if (content[0] === 31 && content[1] === 139) content = gunzipSync(content, { maxOutputLength: limit })
  } catch (error) {
    if (error instanceof Error && 'statusCode' in error) throw error
    if ((error as NodeJS.ErrnoException).code === 'ERR_BUFFER_TOO_LARGE') throw failure('Structure exceeds the upload limit', 413)
    throw failure(signal.aborted ? 'RCSB request timed out' : 'Could not download structure from RCSB', 502)
  }
  const text = content.toString('latin1')
  if (!(format === 'cif' ? /^\s*data_/i.test(text) && /^_atom_site\.Cartn_x\b/im.test(text) : /^(ATOM {2}|HETATM)/m.test(text))) {
    throw failure('RCSB response contains no recognizable coordinates', 502)
  }
  return { name, content, source: { id: entry, format, assembly, url, downloadedAt: new Date().toISOString() } }
}
