import { useEffect, useRef, useState } from 'react'
import { Alert, Button, Dialog, DialogActions, DialogContent, DialogTitle, IconButton, LinearProgress, Stack, Tooltip, Typography } from '@mui/material'
import OpenInNew from '@mui/icons-material/OpenInNew'
import { accountRequest, bytes } from '../lib/accounts'

type Item = { key: string; project: boolean; name: string; workspaceName: string; bytes: number; deleted: number; expires: number }
type Bin = { items: Item[]; snapshot: string; days: number }

export function Trash({ owner, changed, inWorkspace, standalone }: {
  owner?: string; changed?: () => void; inWorkspace?: boolean; standalone?: boolean
}) {
  const [bin, setBin] = useState<Bin>()
  const section = useRef<HTMLDivElement>(null)
  const updates = useRef<BroadcastChannel | null>(null)
  useEffect(() => {
    if (!owner && window.location.hash === '#trash') section.current?.scrollIntoView()
  }, [owner])
  const [error, setError] = useState('')
  const [busy, setBusy] = useState(false)
  const [confirmation, setConfirmation] = useState<{ item?: Item; snapshot: string }>()
  const [revision, refresh] = useState(0)
  const route = standalone ? 'trash' : owner ? `v1/admin/trash?owner=${encodeURIComponent(owner)}` : 'account/trash'
  useEffect(() => {
    if (typeof BroadcastChannel === 'undefined') return
    const channel = new BroadcastChannel('dvbfixer-trash')
    updates.current = channel
    channel.onmessage = () => {
      setConfirmation(undefined)
      setBin(undefined)
      refresh(n => n + 1)
    }
    return () => { updates.current = null; channel.close() }
  }, [])
  useEffect(() => {
    let active = true
    accountRequest<Bin>(route).then(result => { if (active) setBin(result) })
      .catch(e => { if (active) setError(String(e)) })
    return () => { active = false }
  }, [route, revision])
  async function apply(action: 'restore' | 'purge' | 'empty', item?: Item) {
    if (!bin || busy) return
    if (action !== 'restore' && confirmation?.snapshot !== bin.snapshot) return
    setConfirmation(undefined)
    setBusy(true)
    setError('')
    try {
      await accountRequest(route, { action, key: item?.key, snapshot: bin.snapshot })
    }
    catch (e) { setError(String(e)) }
    finally {
      setBusy(false); setBin(undefined); refresh(n => n + 1); changed?.()
      if (updates.current) updates.current.postMessage(action)
      else if (typeof BroadcastChannel !== 'undefined') {
        const channel = new BroadcastChannel('dvbfixer-trash')
        channel.postMessage(action)
        channel.close()
      }
    }
  }
  return <Stack ref={section} spacing={1}>
    <Stack direction="row" flexWrap="wrap" alignItems="center" justifyContent="space-between">
      <Stack direction="row" alignItems="center" spacing={0.5}>
        <Typography variant="subtitle1">Trash{bin && ` · ${bytes(bin.items.reduce((sum, item) => sum + item.bytes, 0))}`}</Typography>
        {inWorkspace && <Tooltip title="Open trash in a new tab">
          <IconButton href={standalone ? '/#trash' : '/account#trash'} target="_blank" rel="noopener" aria-label="Open trash in a new tab">
            <OpenInNew fontSize="small" />
          </IconButton>
        </Tooltip>}
      </Stack>
      <Button disabled={busy} onClick={() => { setError(''); refresh(n => n + 1) }}>Refresh trash</Button>
      <Button color="error" disabled={busy || !bin?.items.length} onClick={() => bin && setConfirmation({ snapshot: bin.snapshot })}>Empty trash</Button>
    </Stack>
    {error && <Alert severity="error">{error}</Alert>}
    {(!bin && !error || busy) && <LinearProgress />}
    {bin && <Typography variant="caption">{standalone ? 'Automatic deletion is off. Trash counts toward workspace storage.'
      : `Trash counts toward storage. ${bin.days ? `Automatic deletion after ${bin.days} days.` : 'Automatic deletion is off.'}`}</Typography>}
    {bin && !bin.items.length && <Typography variant="body2">Trash is empty.</Typography>}
    <Stack sx={{ maxHeight: '40vh', overflow: 'auto' }}>
      {bin?.items.map(item => <Stack key={item.key} sx={{ py: 1, borderTop: 1, borderColor: 'divider', overflowWrap: 'anywhere' }}>
        <Typography variant="body2">{item.project ? 'Workspace' : item.workspaceName} · {item.name} · {bytes(item.bytes)}</Typography>
        <Typography variant="caption">Deleted {new Date(item.deleted).toLocaleString()}
          {item.expires ? ` · Expires ${new Date(item.expires).toLocaleString()}` : ''}</Typography>
        <Stack direction="row" flexWrap="wrap">
          <Button disabled={busy} onClick={() => apply('restore', item)}>Restore</Button>
          <Button disabled={busy} color="error" onClick={() => setConfirmation({ item, snapshot: bin.snapshot })}>Delete permanently</Button>
        </Stack>
      </Stack>)}
    </Stack>
    {confirmation && bin && <Dialog open maxWidth="xs" fullWidth onClose={() => setConfirmation(undefined)}>
      <DialogTitle>{confirmation.item ? 'Delete permanently?' : 'Empty trash?'}</DialogTitle>
      <DialogContent sx={{ overflowWrap: 'anywhere' }}>
        {confirmation.item ? confirmation.item.name : `All items in trash (${bin.items.length}) across all workspaces`}
        {owner ? ` for ${owner}` : ''} will be permanently deleted. This cannot be undone.
      </DialogContent>
      <DialogActions>
        <Button autoFocus onClick={() => setConfirmation(undefined)}>Cancel</Button>
        <Button variant="contained" color="error" disabled={busy || confirmation.snapshot !== bin.snapshot}
          onClick={() => apply(confirmation.item ? 'purge' : 'empty', confirmation.item)}>
          Delete permanently
        </Button>
      </DialogActions>
    </Dialog>}
  </Stack>
}
