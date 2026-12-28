import { createContext, useContext, useEffect, useState, type ReactNode } from 'react'
import { Alert, Box, Button, Dialog, DialogActions, DialogContent, LinearProgress, Stack, Typography } from '@mui/material'
import DeleteOutline from '@mui/icons-material/DeleteOutline'
import AccountCircleOutlined from '@mui/icons-material/AccountCircleOutlined'
import { accountRequest, bytes } from '../lib/accounts'
import { useWorkspaceStore } from '../stores/workspaceStore'
import { useCpu, useRestricted } from '../hooks/useRestricted'
import { Trash } from './Trash'

type Usage = {
  trashBytes: number
  used: number
  quota: number
  projects: { id: string; name: string; bytes: number; trashed: boolean }[]
  sessions: { created: number; until: number; isCurrent: number }[]
}

function useUsage(revision: number, workspaces?: unknown[]) {
  const [usage, setUsage] = useState<Usage>()
  const [failed, setFailed] = useState(false)
  useEffect(() => {
    let active = true
    let pending = false
    const refresh = async () => {
      if (pending || document.hidden) return
      pending = true
      try {
        const result = await accountRequest<Usage>('account')
        if (active) { setUsage(result); setFailed(false) }
      } catch {
        if (active) setFailed(true)
      } finally { pending = false }
    }
    // Coalesce workspace initialization and consecutive artifact updates.
    const timer = window.setTimeout(refresh, 400)
    window.addEventListener('focus', refresh)
    document.addEventListener('visibilitychange', refresh)
    return () => {
      active = false
      window.clearTimeout(timer)
      window.removeEventListener('focus', refresh)
      document.removeEventListener('visibilitychange', refresh)
    }
  }, [revision, workspaces])
  return { usage, failed }
}

function StorageMeter({ usage }: { usage: Usage }) {
  const percent = usage.quota ? Math.min(100, 100 * usage.used / usage.quota) : 100
  return <LinearProgress aria-label="Storage usage" variant="determinate" value={percent}
    color={percent >= 95 ? 'error' : percent >= 80 ? 'warning' : 'primary'} sx={{ borderRadius: 2 }} />
}

const UsageContext = createContext<ReturnType<typeof useUsage> | null>(null)

export function WorkspaceUsageProvider({ children }: { children: ReactNode }) {
  const revision = useWorkspaceStore(s => s.revision)
  const workspaces = useWorkspaceStore(s => s.workspaces)
  const result = useUsage(revision, workspaces)
  return <UsageContext.Provider value={result}><TrashSync>{children}</TrashSync></UsageContext.Provider>
}

export function TrashSync({ children }: { children: ReactNode }) {
  useEffect(() => {
    if (typeof BroadcastChannel === 'undefined') return
    const channel = new BroadcastChannel('dvbfixer-trash')
    channel.onmessage = event => {
      const state = useWorkspaceStore.getState()
      void state.refresh().catch(() => {})
      if (event.data === 'restore' && state.active) void state.reload().catch(() => {})
    }
    return () => channel.close()
  }, [])
  return children
}

export function WorkspaceUsageBar({ workspace }: { workspace?: string }) {
  const state = useContext(UsageContext)
  const [open, setOpen] = useState(false)
  const restricted = useRestricted()
  const cpu = useCpu()
  if (!state && restricted && !cpu) return null
  const { usage, failed } = state ?? {}
  const project = workspace && usage?.projects.find(p => !p.trashed && p.id === workspace)
  return <Box sx={{ flex: '1 1 152px', minWidth: 0, mr: 'auto', fontVariantNumeric: 'tabular-nums' }}>
    {state && <Typography variant="caption" component="div" color="text.secondary" sx={{ lineHeight: '16px', mb: 0.4 }}>
      {failed ? 'Storage unavailable' : usage ? `Storage: ${bytes(usage.used)} / ${bytes(usage.quota)}` : 'Storage…'}
    </Typography>}
    {(!state || failed) && <Button startIcon={<DeleteOutline />} onClick={() => setOpen(true)}>Trash</Button>}
    {usage && !failed && <>
      <StorageMeter usage={usage} />
      <Stack direction="row" alignItems="center" justifyContent="space-between" flexWrap="wrap" sx={{ mt: 0.5, columnGap: 1 }}>
        {project && <Typography variant="caption" color="text.secondary">
          Workspace: {bytes(project.bytes)}
        </Typography>}
        <Button startIcon={<DeleteOutline />} size="small" sx={{ px: 0.5, ml: 'auto', fontSize: '0.75rem' }}
          onClick={() => setOpen(true)}>Trash: {bytes(usage.trashBytes)}</Button>
      </Stack>
    </>}
    <Dialog open={open} onClose={() => setOpen(false)} slotProps={{ paper: { 'aria-label': state ? 'Account trash' : 'Trash' } }}
      fullWidth maxWidth="sm">
      <DialogContent><Trash inWorkspace standalone={!state} changed={() => {
        if (typeof BroadcastChannel !== 'undefined') return
        const state = useWorkspaceStore.getState()
        void state.refresh().catch(() => {})
        if (state.active) void state.reload().catch(() => {})
      }} /></DialogContent>
      <DialogActions><Button onClick={() => setOpen(false)}>Close</Button></DialogActions>
    </Dialog>
  </Box>
}

export function AccountButton({ id, name }: { id: string; name: string }) {
  return <Button href="/account" target="_blank" rel="noopener" startIcon={<AccountCircleOutlined />}
    title={`My account · ${id}`} aria-label={`My account · ${id}`} sx={{ whiteSpace: 'nowrap' }}>
    <Box component="span" sx={{ overflow: 'hidden', textOverflow: 'ellipsis', maxWidth: '18ch' }}>{name || id}</Box>
  </Button>
}

export function AccountStorage({ revoke }: { revoke: () => void }) {
  const [revision, setRevision] = useState(0)
  const [error, setError] = useState('')
  async function revokeOthers() {
    try {
      await accountRequest('account/revoke-others', {})
      setError('')
      setRevision(n => n + 1)
    } catch (e) { setError(String(e)) }
  }
  const { usage, failed } = useUsage(revision)
  if (failed) return <Alert severity="warning" action={<Button onClick={() => setRevision(n => n + 1)}>Retry</Button>}>
    Could not load storage and sessions.
  </Alert>
  if (!usage) return <LinearProgress aria-label="Loading storage" />
  const projects = usage.projects.filter(p => !p.trashed).sort((a, b) => b.bytes - a.bytes)
  return <Stack spacing={1.5}>
    <Box sx={{ display: 'flex', justifyContent: 'space-between', alignItems: 'center' }}>
      <Typography variant="subtitle1">Storage</Typography>
      <Button onClick={() => setRevision(n => n + 1)}>Refresh</Button>
    </Box>
    <Typography variant="h6">{bytes(usage.used)} of {bytes(usage.quota)} used</Typography>
    <StorageMeter usage={usage} />
    <Typography color="text.secondary">
      {usage.used > usage.quota ? `${bytes(usage.used - usage.quota)} over quota` : `${bytes(usage.quota - usage.used)} available`}
      {' · '}{projects.length} owned workspaces
    </Typography>
    <Box sx={{ maxHeight: '28vh', overflow: 'auto' }}>
      {projects.map(p => <Stack key={p.id} direction="row" justifyContent="space-between" spacing={2} sx={{ py: 0.5 }}>
        <Typography noWrap title={p.name}>{p.name}</Typography>
        <Typography sx={{ whiteSpace: 'nowrap' }}>{bytes(p.bytes)}</Typography>
      </Stack>)}
    </Box>
    <Typography variant="caption" color="text.secondary">Active: {bytes(usage.used - usage.trashBytes)} · Trash: {bytes(usage.trashBytes)}. Workspace sizes include run files, diagnostics and trash.</Typography>
    <Trash changed={() => setRevision(n => n + 1)} />
    <details><summary>Active sessions ({usage.sessions.length})</summary>
      {usage.sessions.map(s => <p key={s.created}>{s.isCurrent ? 'This session' : 'Other session'} · {new Date(s.created).toLocaleString()}
        <br />Expires {new Date(s.until).toLocaleString()}</p>)}
      {error && <Alert severity="error">{error}</Alert>}
      {usage.sessions.length > 1 && <Button onClick={revokeOthers}>Sign out other sessions</Button>}
      <Button onClick={revoke}>Sign out everywhere</Button>
    </details>
  </Stack>
}
