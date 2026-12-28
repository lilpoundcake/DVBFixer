import { useEffect, useRef, useState } from 'react'
import { Alert, Button, LinearProgress, Stack, Typography } from '@mui/material'
import { accountRequest, bytes } from '../lib/accounts'

type Item = { key: string; project: boolean; name: string; workspaceName: string; bytes: number; deleted: number; expires: number }
type Bin = { items: Item[]; snapshot: string; days: number }

export function Trash({ owner, changed }: { owner?: string; changed: () => void }) {
  const [bin, setBin] = useState<Bin>()
  const section = useRef<HTMLDivElement>(null)
  useEffect(() => {
    if (!owner && window.location.hash === '#trash') section.current?.scrollIntoView()
  }, [owner])
  const [error, setError] = useState('')
  const [busy, setBusy] = useState(false)
  const [revision, refresh] = useState(0)
  const route = owner ? `v1/admin/trash?owner=${encodeURIComponent(owner)}` : 'account/trash'
  useEffect(() => {
    let active = true
    accountRequest<Bin>(route).then(result => { if (active) setBin(result) })
      .catch(e => { if (active) setError(String(e)) })
    return () => { active = false }
  }, [route, revision])
  async function apply(action: 'restore' | 'purge' | 'empty', item?: Item) {
    if (!bin || busy) return
    if (action !== 'restore' && !confirm(`Permanently delete ${item?.name ?? `all ${bin.items.length} trash items`}${owner ? ` for ${owner}` : ''}? This cannot be undone.`)) return
    setBusy(true)
    setError('')
    try {
      await accountRequest(route, { action, key: item?.key, snapshot: bin.snapshot })
      if (typeof BroadcastChannel !== 'undefined') {
        const channel = new BroadcastChannel('dvbfixer-trash')
        channel.postMessage(action)
        channel.close()
      }
    }
    catch (e) { setError(String(e)) }
    finally { setBusy(false); setBin(undefined); refresh(n => n + 1); changed() }
  }
  return <Stack ref={section} spacing={1}>
    <Stack direction="row" flexWrap="wrap" alignItems="center" justifyContent="space-between">
      <Typography variant="subtitle1">Trash{bin && ` · ${bytes(bin.items.reduce((sum, item) => sum + item.bytes, 0))}`}</Typography>
      <Button disabled={busy} onClick={() => { setError(''); refresh(n => n + 1) }}>Refresh trash</Button>
      <Button color="error" disabled={busy || !bin?.items.length} onClick={() => apply('empty')}>Empty trash</Button>
    </Stack>
    {error && <Alert severity="error">{error}</Alert>}
    {(!bin && !error || busy) && <LinearProgress />}
    {bin && <Typography variant="caption">Trash counts toward storage. {bin.days ? `Automatic deletion after ${bin.days} days.` : 'Automatic deletion is off.'}</Typography>}
    {bin && !bin.items.length && <Typography variant="body2">Trash is empty.</Typography>}
    <Stack sx={{ maxHeight: '40vh', overflow: 'auto' }}>
      {bin?.items.map(item => <Stack key={item.key} sx={{ py: 1, borderTop: 1, borderColor: 'divider', overflowWrap: 'anywhere' }}>
        <Typography variant="body2">{item.project ? 'Workspace' : item.workspaceName} · {item.name} · {bytes(item.bytes)}</Typography>
        <Typography variant="caption">Deleted {new Date(item.deleted).toLocaleString()}
          {item.expires ? ` · Expires ${new Date(item.expires).toLocaleString()}` : ''}</Typography>
        <Stack direction="row" flexWrap="wrap">
          <Button disabled={busy} onClick={() => apply('restore', item)}>Restore</Button>
          <Button disabled={busy} color="error" onClick={() => apply('purge', item)}>Delete permanently</Button>
        </Stack>
      </Stack>)}
    </Stack>
  </Stack>
}
