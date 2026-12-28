import { lazy, Suspense, useEffect, useState, type FormEvent, type ReactNode } from 'react'
import {
  Alert, Box, Button, Checkbox, Dialog, DialogActions, DialogContent, DialogTitle, FormControlLabel,
  IconButton, LinearProgress, MenuItem, Paper, Stack, Tab, Tabs, TextField, Tooltip, Typography,
} from '@mui/material'
import AutorenewIcon from '@mui/icons-material/Autorenew'
import ContentCopyIcon from '@mui/icons-material/ContentCopy'
import { accountRequest, bytes } from '../lib/accounts'
import { downloadApiBlob } from '../lib/api-client'
import { Trash } from './Trash'
const DiagnosticViewport = lazy(async () => ({ default: (await import('./RunStructureInspection')).DiagnosticViewport }))

type User = { id: string; name: string; email: string; quota: number | null; admin: boolean; disabled: boolean; deletedAt: number
  expires: number; last: number; reset: boolean; locked: number }
type Job = { workspace: string; project: string; directory: string; id: string; actor: string; command: string
  created: string; started: string | null; finished: string | null; status: string; exit: number | null }
type Project = { id: string; owner: string; name: string; trashed: boolean; bytes: number }
type Overview = { users: User[]; viewer: string; legacyOwner: string; jobs: Job[]; projects: Project[]; version: string; now: number; capacity: number; free: number
  settings: Record<string, number>; workspaceQuota: number; used: number }
type Entry = { name: string; directory: boolean; bytes: number; modified: number }
type Event = { time: number; actor: string; action?: string; target?: string; method?: string; route?: string; status?: number; request?: string }
type Folder = { workspace: string; name: string; file: string }
const sections = ['Dashboard', 'Users', 'Storage', 'Jobs', 'Files', 'Logs', 'Audit']
const userActions = { delete: 'Delete user', restore: 'Restore user', purgeFiles: 'Delete files', purgeUser: 'Delete permanently' }
const gib = 1024 ** 3
const blank: User = { id: '', name: '', email: '', admin: false, disabled: false, expires: 0, last: 0, quota: null, reset: true, locked: 0, deletedAt: 0 }
const date = (n: number | string) => n ? new Date(n).toLocaleString() : '—'
const admin = <T,>(route: string, data?: unknown) => accountRequest<T>(`v1/admin/${route}`, data)
const row = { display: 'flex', alignItems: 'center', gap: 1.5, flexWrap: 'wrap' }

function Grid({ columns, rows }: { columns: string[]; rows: ReactNode[][] }) {
  return <Paper variant="outlined" sx={{ overflow: 'auto', maxHeight: '68vh' }}>
    <Box component="table" sx={{ width: '100%', borderCollapse: 'collapse', fontSize: 13,
      '& td, & th': { textAlign: 'left', px: 2, py: 1, borderBottom: '1px solid #e4e9f1', whiteSpace: 'nowrap' },
      '& th': { bgcolor: '#eef3fa', position: 'sticky', top: 0, zIndex: 1 }, '& tr:hover': { bgcolor: '#f6f9fd' } }}>
      <thead><tr>{columns.map(c => <th key={c}>{c}</th>)}</tr></thead>
      <tbody>{rows.map((r, i) => <tr key={i}>{r.map((v, j) => <td key={j}>{v}</td>)}</tr>)}</tbody>
    </Box>
    {!rows.length && <Typography sx={{ p: 3 }}>No matching records.</Typography>}
  </Paper>
}

function Meter({ used, max }: { used: number; max: number }) {
  const percent = max ? used / max * 100 : 100
  return <Box sx={{ minWidth: 140 }}>
    {bytes(used)} / {bytes(max)}
    <LinearProgress variant="determinate" value={Math.min(100, percent)} sx={{ mt: 0.6 }}
      color={percent >= 95 ? 'error' : percent >= 80 ? 'warning' : 'primary'} />
  </Box>
}

function TemporaryPassword() {
  const [password, setPassword] = useState('')
  const [generated, setGenerated] = useState(false)
  const [message, setMessage] = useState('')
  function generate() {
    const random = crypto.getRandomValues(new Uint8Array(18))
    setPassword(btoa(String.fromCharCode(...random)).replaceAll('+', '-').replaceAll('/', '_'))
    setGenerated(true)
    setMessage('Copy the temporary password before saving.')
  }
  async function copy() {
    try {
      await navigator.clipboard.writeText(password)
      setMessage('Password copied.')
    } catch { setMessage('Clipboard unavailable. Select the password and copy it manually.') }
  }
  return <Box sx={{ display: 'flex', alignItems: 'flex-start', gap: 0.5 }}>
    <TextField name="password" label="Temporary password" required fullWidth autoComplete="new-password"
      type={generated ? 'text' : 'password'} value={password}
      onChange={event => { setPassword(event.target.value); setGenerated(false); setMessage('') }}
      slotProps={{ htmlInput: { minLength: 12, maxLength: 256, spellCheck: false }, formHelperText: { role: 'status' } }}
      helperText={message || '12–256 characters. Must be changed at next login.'} />
    <Tooltip title="Generate temporary password">
      <IconButton type="button" aria-label="Generate temporary password" onClick={generate}><AutorenewIcon /></IconButton>
    </Tooltip>
    <Tooltip title="Copy temporary password">
      <span><IconButton type="button" aria-label="Copy temporary password" disabled={!password} onClick={copy}>
        <ContentCopyIcon />
      </IconButton></span>
    </Tooltip>
  </Box>
}

function UserDialog({ user, close, save }: { user: User; close: () => void; save: (data: object) => Promise<void> }) {
  const [error, setError] = useState('')
  const [busy, setBusy] = useState(false)
  const [resetPassword, setResetPassword] = useState(!user.id)
  async function submit(event: FormEvent<HTMLFormElement>) {
    event.preventDefault()
    const f = new FormData(event.currentTarget)
    setBusy(true)
    try {
      await save({ create: !user.id, id: user.id || f.get('id'), name: f.get('name'), email: f.get('email'),
        ...(resetPassword && { password: f.get('password') }), admin: f.has('admin'), disabled: f.has('disabled'),
        quota: f.get('quota') ? Math.round(Number(f.get('quota')) * gib) : null,
        expires: f.get('expires') ? Date.parse(String(f.get('expires'))) : 0 })
      close()
    } catch (e) { setError(String(e)); setBusy(false) }
  }
  return <Dialog open onClose={close} maxWidth="xs" fullWidth>
    <form onSubmit={submit}>
      <DialogTitle>{user.id ? `Edit ${user.id}` : 'New account'}</DialogTitle>
      <DialogContent><Stack spacing={2} sx={{ pt: 1 }}>
        {error && <Alert severity="error">{error}</Alert>}
        {!user.id && <TextField name="id" label="Username" autoComplete="off" required />}
        <TextField name="name" label="Display name" defaultValue={user.name} />
        <TextField name="email" label="Email" defaultValue={user.email} type="email" />
        {user.id && <FormControlLabel label="Reset password and sign out all sessions"
          control={<Checkbox checked={resetPassword} onChange={e => setResetPassword(e.target.checked)} />} />}
        {resetPassword && <TemporaryPassword />}
        <TextField name="quota" label="Storage (GiB)" defaultValue={user.quota === null ? '' : user.quota / gib}
          helperText="Leave blank to inherit the default. Zero blocks new writes." />
        <TextField name="expires" label="Expires at midnight UTC" type="date" slotProps={{ inputLabel: { shrink: true } }}
          defaultValue={user.expires ? new Date(user.expires).toISOString().slice(0, 10) : ''} />
        <Box sx={row}>{(['admin', 'disabled'] as const).map(key =>
          <FormControlLabel key={key} control={<Checkbox name={key} defaultChecked={user[key]} />}
            label={key === 'admin' ? 'Administrator' : 'Disabled'} />)}</Box>
      </Stack></DialogContent>
      <DialogActions><Button onClick={close}>Cancel</Button><Button disabled={busy} type="submit" variant="contained">Save</Button></DialogActions>
    </form>
  </Dialog>
}

export function Administration({ logout }: { logout: () => void }) {
  const [overview, setOverview] = useState<Overview>()
  const [tab, setTab] = useState('Dashboard')
  const [trashOwner, setTrashOwner] = useState('')
  const [query, setQuery] = useState('')
  const [days, setDays] = useState(30)
  const [error, setError] = useState('')
  const [editing, setEditing] = useState<User>()
  const [deleted, setDeleted] = useState(false)
  const [targetUser, setTargetUser] = useState<User>()
  const [action, setAction] = useState<keyof typeof userActions>('delete')
  function confirmAction(user: User, operation: keyof typeof userActions) {
    setAction(operation)
    setConfirmation('')
    setTargetUser(user)
    setError('')
  }
  const [confirmation, setConfirmation] = useState('')
  const [saving, setSaving] = useState(false)
  const [folder, setFolder] = useState<Folder>()
  const [entries, setEntries] = useState<Entry[]>([])
  const [structure, setStructure] = useState<Folder>()
  const [preview, setPreview] = useState<{ name: string; text: string; truncated: boolean }>()
  const [events, setEvents] = useState<Event[]>([])
  const [revision, refresh] = useState(0)
  const reload = () => refresh(n => n + 1)
  const fail = (e: unknown) => setError(String(e))
  useEffect(() => {
    let valid = true
    setError('')
    admin<Overview>('overview').then(v => { if (valid) setOverview(v) }).catch(fail)
    return () => { valid = false }
  }, [revision])
  useEffect(() => {
    let valid = true
    setEvents([])
    setEntries([])
    if (tab === 'Logs' || tab === 'Audit') {
      admin<Event[]>(tab.toLowerCase()).then(v => { if (valid) setEvents(v) }).catch(fail)
    }
    if (folder && tab === 'Files') {
      admin<Entry[]>(`files?${new URLSearchParams(folder)}`).then(v => { if (valid) setEntries(v) }).catch(fail)
    }
    return () => { valid = false }
  }, [revision, tab, folder])
  function navigate(section: string, directory?: Folder) {
    setQuery('')
    setTab(section)
    setFolder(directory)
    setError('')
  }
  async function update(route: string, data: object) {
    await admin(route, data)
    reload()
  }
  function showFile(location: Folder, download = false) {
    const params = new URLSearchParams(location)
    const name = location.file.split('/').pop()!
    if (download) return void downloadApiBlob(`/api/v1/admin/download?${params}`, name).catch(fail)
    admin<{ text: string; truncated: boolean }>(`preview?${params}`).then(v => setPreview({ name, ...v })).catch(fail)
  }
  if (!overview) return error ? <Alert severity="error" action={<Button onClick={reload}>Retry</Button>}>{error}</Alert> : <LinearProgress />
  const { projects, users, settings, jobs, now } = overview
  const affected = projects.filter(p => p.owner === targetUser?.id)
  const purge = action === 'purgeFiles' || action === 'purgeUser'
  const viewer = users.find(u => u.id === overview.viewer)
  const matches = (item: unknown) => JSON.stringify(item).toLowerCase().includes(query.trim().toLowerCase())
  const recent = jobs.filter(j => !days || Date.parse(j.created) >= now - days * 86400000)
  const active = (j: Job) => j.status === 'running' || j.status === 'queued'
  const cards = [
    ['Accounts', users.filter(u => !u.deletedAt).length], ['Active workspaces', projects.filter(p => !p.trashed).length],
    ['Running / queued now', jobs.filter(active).length], ['Jobs in period', recent.length],
    ['Failed in period', recent.filter(j => j.status === 'failed').length], ['Free on /data', bytes(overview.free)],
  ]
  const projectRows = projects.filter(matches).map(p => [p.owner, p.name, bytes(p.bytes), p.trashed ? 'In trash' :
    <Button onClick={() => navigate('Files', { workspace: p.id, name: p.name, file: '' })}>Browse</Button>])
  return <Box sx={{ height: '100dvh', overflow: 'auto', bgcolor: '#f5f7fb', color: '#1d3255' }}>
    <Box sx={{ ...row, bgcolor: '#162f55', color: 'white', py: 1.5, px: 3 }}>
      <Typography variant="h6" sx={{ flex: 1 }}>DVBFixer · Administration</Typography>
      <Typography variant="caption">v{overview.version}</Typography>
      <Button color="inherit" href="/">Workspace</Button><Button color="inherit" href="/account" title="My account">{viewer?.name || overview.viewer}</Button>
      <Button color="inherit" onClick={logout}>Sign out</Button>
    </Box>
    <Stack spacing={2.5} sx={{ mx: 'auto', maxWidth: 1380, px: { xs: 2, md: 4 }, pb: 5 }}>
      <Tabs value={tab} variant="scrollable" onChange={(_, value) => navigate(value)}>
        {sections.map(s => <Tab key={s} value={s} label={s} />)}
      </Tabs>
      <Box sx={row}>
        <Typography variant="h5" sx={{ flex: 1 }}>{tab}</Typography>
        {tab !== 'Dashboard' && <TextField label="Filter" value={query} onChange={e => setQuery(e.target.value)} />}
        {tab === 'Dashboard' && [1, 7, 30, 0].map(n => <Button key={n} variant={n === days ? 'contained' : 'text'}
          onClick={() => setDays(n)}>{n ? `${n}d` : 'All'}</Button>)}
        <Button onClick={reload}>Refresh</Button>
        {tab === 'Users' && <>
          <Button variant="outlined" onClick={() => { setDeleted(!deleted); setQuery('') }}>
            {deleted ? 'Back to users' : `Deleted (${users.filter(u => u.deletedAt).length})`}
          </Button>
          {!deleted && <Button variant="contained" onClick={() => setEditing(blank)}>Add user</Button>}
        </>}
      </Box>
      {error && <Alert severity="error" onClose={() => setError('')}>{error}</Alert>}
      {tab === 'Dashboard' && <>
        <Box sx={{ display: 'grid', gridTemplateColumns: 'repeat(auto-fit,minmax(170px,1fr))', gap: 2 }}>
          {cards.map(([label, count]) => <Paper key={label} variant="outlined" sx={{ p: 2 }}>
            <Typography color="text.secondary">{label}</Typography><Typography variant="h4">{count}</Typography>
          </Paper>)}
        </Box>
        <Typography variant="h6">Managed jobs by tool · retained workspaces</Typography>
        <Grid columns={['Tool', 'Runs', 'Succeeded', 'Failed', 'Cancelled', 'Share']} rows={
          [...new Set(recent.map(j => j.command))].map(command => {
            const group = recent.filter(j => j.command === command)
            return [command, group.length, ...['succeeded', 'failed', 'cancelled'].map(s => group.filter(j => j.status === s).length),
              <LinearProgress variant="determinate" value={group.length / recent.length * 100} sx={{ minWidth: 130 }} />]
          })} />
      </>}
      {tab === 'Users' && <Grid columns={['Username', 'Role', 'Status', 'Last login', 'Storage', 'Projects', 'Jobs', 'Actions']}
        rows={users.filter(u => !!u.deletedAt === deleted && matches(u)).map(u => {
          const owned = projects.filter(p => p.owner === u.id)
          return [u.id, u.admin ? 'Admin' : 'User', u.deletedAt ? `Deleted ${date(u.deletedAt)}` : u.disabled ? 'Disabled' : u.locked > now ? 'Locked' :
            u.expires && u.expires < now ? 'Expired' : u.reset ? 'Password change' : 'Active', date(u.last),
          <Meter used={owned.reduce((n, p) => n + p.bytes, 0)} max={u.quota ?? settings.defaultQuota} />,
          owned.length, jobs.filter(j => j.actor === u.id).length,
          <>{!deleted && <><Button onClick={() => setEditing(u)}>Edit</Button><Button onClick={() => {
            if (confirm(`Sign ${u.id} out everywhere?`)) void update('users', { id: u.id, create: false, revoke: true }).catch(fail)
          }}>Revoke sessions</Button></>}
          {u.id !== overview.viewer && <Button color={deleted ? 'primary' : 'error'}
            onClick={() => confirmAction(u, deleted ? 'restore' : 'delete')}>{deleted ? 'Restore' : 'Delete'}</Button>}
          {deleted && <>
            <Button color="error" disabled={!owned.length} onClick={() => confirmAction(u, 'purgeFiles')}>Delete files</Button>
            {u.id === overview.legacyOwner ? <Typography variant="caption">Configured legacy owner</Typography> :
              <Button color="error" onClick={() => confirmAction(u, 'purgeUser')}>Delete permanently</Button>}
          </>}</>]
        })} />}
      {targetUser && <Dialog open maxWidth="xs" fullWidth onClose={() => { if (!saving) setTargetUser(undefined) }}>
        <DialogTitle>{userActions[action]}: {targetUser.id}?</DialogTitle>
        <DialogContent><Stack spacing={2} sx={{ pt: 1 }}>
          {purge ? <Alert severity="error">
            Permanently delete all {affected.length} owned projects ({bytes(affected.reduce((n, p) => n + p.bytes, 0))}),
            including files, runs and trash. This cannot be undone. {action === 'purgeFiles'
              ? 'The account stays in Deleted. Restoring it will not recover these files.'
              : 'The account and its access to shared projects will also be removed. The username can be reused.'}
          </Alert> : <Alert severity="warning">{action === 'restore'
            ? 'The account will be disabled with no admin privileges. Set a temporary password and enable it in Edit to restore access to its projects.'
            : 'This removes the password and admin privileges and ends all sessions. Projects and files remain on disk. The username stays reserved for recovery.'}</Alert>}
          <TextField autoFocus label={`Type ${targetUser.id} to confirm`} value={confirmation}
            onChange={event => setConfirmation(event.target.value)} />
        </Stack></DialogContent>
        <DialogActions>
          <Button disabled={saving} onClick={() => setTargetUser(undefined)}>Cancel</Button>
          <Button disabled={saving || confirmation !== targetUser.id} color={action === 'restore' ? 'primary' : 'error'} variant="contained"
            onClick={async () => {
              setSaving(true)
              try {
                await update('users', { id: targetUser.id, action, confirm: confirmation, deletedAt: targetUser.deletedAt })
                setDeleted(purge)
                setQuery('')
              } catch (e) { fail(e) }
              finally { setTargetUser(undefined); setSaving(false) }
            }}>{userActions[action]}</Button>
        </DialogActions>
      </Dialog>}
      {editing && <UserDialog user={editing} close={() => setEditing(undefined)} save={data => update('users', data)} />}
      {tab === 'Storage' && <>
        <Paper variant="outlined" sx={{ p: 2 }}>
          <Typography>Physical volume · /data</Typography>
          <Meter used={overview.capacity - overview.free} max={overview.capacity} />
          <Typography sx={{ my: 2 }}>Projects including trash: {bytes(overview.used)} · Per workspace: {overview.workspaceQuota ? bytes(overview.workspaceQuota) : 'unlimited'}</Typography>
          <Box component="form" key={JSON.stringify(settings)} sx={row} onSubmit={e => {
            e.preventDefault()
            const data = Object.fromEntries([...new FormData(e.currentTarget)].map(([k, v]) => [k, k === 'trashDays' ? Number(v) : Math.round(Number(v) * gib)]))
            void update('settings', data).catch(fail)
          }}>
            {Object.entries({ defaultQuota: 'Default per user', totalQuota: 'All projects (0 = unlimited)', reserve: 'Free space reserve' }).map(([k, label]) =>
              <TextField key={k} required name={k} label={`${label} · GiB`} defaultValue={settings[k] / gib} sx={{ minWidth: 230 }} />)}
            <TextField name="trashDays" type="number" label="Trash days (0 = off)" defaultValue={settings.trashDays}
              required slotProps={{ htmlInput: { min: 0, max: 3650, step: 1 } }} />
            <Button type="submit" variant="contained">Save limits</Button>
          </Box>
        </Paper>
      </>}
      {tab === 'Storage' && <Paper variant="outlined" sx={{ p: 2 }}>
        <TextField select size="small" label="Trash by user" value={trashOwner}
          sx={{ width: '100%', maxWidth: 320, mb: 1.5, '& .MuiSelect-select': { display: 'flex', alignItems: 'center', height: '100%' } }}
          slotProps={{ select: { displayEmpty: true }, inputLabel: { shrink: true } }} onChange={e => setTrashOwner(e.target.value)}>
          <MenuItem value="">Select user</MenuItem>
          {users.map(user => <MenuItem key={user.id} value={user.id}>
            <Typography component="span" variant="body2" noWrap title={user.id}>{user.id}</Typography>
          </MenuItem>)}
        </TextField>
        {trashOwner && <Trash key={trashOwner} owner={trashOwner} changed={reload} />}
      </Paper>}
      {(tab === 'Storage' || (tab === 'Files' && !folder)) && <Grid columns={['Owner', 'Workspace', 'Storage', 'Files']} rows={projectRows} />}
      {tab === 'Jobs' && <Grid columns={['Submitted', 'User', 'Project', 'Tool', 'Status', 'Duration', 'Exit', 'Inspect']}
        rows={jobs.filter(matches).map(j => {
          const dir = { workspace: j.workspace, name: j.project, file: j.directory }
          return [date(j.created), j.actor, j.project, j.command, j.status,
            j.started ? `${Math.round(((j.finished ? Date.parse(j.finished) : now) - Date.parse(j.started)) / 1000)} s` : '—',
            j.exit ?? '—', <><Button onClick={() => navigate('Files', dir)}>Files</Button>
              {['stdout.log', 'stderr.log', 'job.json'].map(file =>
                <Button key={file} onClick={() => showFile({ ...dir, file: `${j.directory}/${file}` })}>{file}</Button>)}
              {!active(j) && <Button onClick={() => void downloadApiBlob(
                `/api/v1/admin/bundle?workspace=${j.workspace}&job=${j.id}`, `debug-${j.id}.tar.gz`,
              ).catch(fail)}>Debug archive</Button>}
              {active(j) && <Button color="error" onClick={() => {
                if (confirm(`Cancel ${j.command} in ${j.project}?`)) void update(`cancel?workspace=${j.workspace}&job=${j.id}`, {}).catch(fail)
              }}>Cancel</Button>}</>]
        })} />}
      {tab === 'Files' && folder && <>
        <Box sx={row}><Button onClick={() => navigate('Files', folder.file ?
          { ...folder, file: folder.file.split('/').slice(0, -1).join('/') } : undefined)}>↑ Up</Button>
          <Typography>{folder.name} / {folder.file}</Typography></Box>
        <Grid columns={['Name', 'Size', 'Modified', 'Read-only access']} rows={entries.filter(matches).map(e => {
          const target = { ...folder, file: [folder.file, e.name].filter(Boolean).join('/') }
          return [e.name, e.directory ? '—' : bytes(e.bytes), date(e.modified), e.directory ?
            <Button onClick={() => navigate('Files', target)}>Open</Button> :
            <><Button onClick={() => showFile(target)}>Preview</Button>
              {/\.(pdb|cif|mmcif)$/i.test(e.name) && <Button onClick={() => setStructure(target)}>3D</Button>}
              <Button onClick={() => showFile(target, true)}>Download</Button></>]
        })} />
      </>}
      {['Logs', 'Audit'].includes(tab) && <>
        <Typography>Latest 500 {tab === 'Logs' ? 'API requests. For stdout and stderr, open Jobs.' : 'account and administration events.'}</Typography>
        <Grid columns={['Time', 'User', 'Action', 'Details', 'Status', 'Request']} rows={events.filter(matches).map(e =>
          [date(e.time), e.actor, e.method ?? e.action, e.route ?? e.target, e.status, e.request])} />
      </>}
    </Stack>
    <Dialog open={!!structure} maxWidth="lg" fullWidth onClose={() => setStructure(undefined)}>
      <DialogTitle>Read-only · {structure?.file}</DialogTitle>
      <DialogContent>{structure && <Suspense fallback={<LinearProgress />}><DiagnosticViewport label={structure.file}
        url={`/api/v1/admin/download?${new URLSearchParams(structure)}`} /></Suspense>}</DialogContent>
      <DialogActions><Button onClick={() => setStructure(undefined)}>Close</Button></DialogActions>
    </Dialog>
    <Dialog open={!!preview} maxWidth="lg" fullWidth onClose={() => setPreview(undefined)}>
      <DialogTitle>{preview?.name}{preview?.truncated && ' · partial preview (128 KiB)'}</DialogTitle>
      <DialogContent><pre style={{ whiteSpace: 'pre-wrap', overflowWrap: 'anywhere' }}>{preview?.text}</pre></DialogContent>
      <DialogActions><Button onClick={() => setPreview(undefined)}>Close</Button></DialogActions>
    </Dialog>
  </Box>
}
