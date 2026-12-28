import { lazy, Suspense, useEffect, useRef, useState, type FormEvent, type ReactNode } from 'react'
import { Alert, Box, Button, Checkbox, FormControlLabel, LinearProgress, Paper, Stack, TextField, Typography } from '@mui/material'
import { AccountContext, LogoutContext } from '../hooks/useRestricted'
import { bindPasswordSession } from '../lib/api-client'
import { accountRequest } from '../lib/accounts'
import { AccountStorage, WorkspaceUsageProvider } from './AccountStorage'
const Administration = lazy(async () => ({ default: (await import('./Administration')).Administration }))

type Principal = { id: string; name: string; email: string; admin: boolean; reset: boolean }
const headers = { 'X-Dvb-Client': 'workspace', 'Content-Type': 'application/json' }

export function PasswordGate({ children }: { children: ReactNode }) {
  const [user, setUser] = useState<Principal | null>()
  const [changing, setChanging] = useState(false)
  const [editing, setEditing] = useState(false)
  const [saved, setSaved] = useState(false)
  const [error, setError] = useState('')
  const [busy, setBusy] = useState(false)
  const [changed, setChanged] = useState(false)
  const channelRef = useRef<BroadcastChannel | null>(null)
  const notifyOtherTabs = () => channelRef.current?.postMessage('changed')
  const profile = location.pathname === '/account'
  useEffect(() => {
    if (typeof BroadcastChannel === 'undefined') return
    const channel = new BroadcastChannel('dvbfixer-session')
    channelRef.current = channel
    channel.onmessage = event => {
      if (event.data === 'changed') location.reload()
      if (event.data?.type === 'profile' && typeof event.data.name === 'string') {
        setUser(current => current && current.id === event.data.id ? { ...current, name: event.data.name } : current)
      }
    }
    return () => { channelRef.current = null; channel.close() }
  }, [])
  useEffect(() => {
    const controller = new AbortController()
    void (async () => {
      const signal = AbortSignal.any([controller.signal, AbortSignal.timeout(30000)])
      const response = await fetch('/api/session', { headers, signal, cache: 'no-store' })
      if (response.status === 401) return setUser(null)
      if (!response.ok) throw new Error('Session check failed')
      const { principal, tab } = await response.json()
      if (controller.signal.aborted) return
      bindPasswordSession(tab)
      setUser(principal)
    })().catch(e => {
      if (!controller.signal.aborted) { setUser(u => u || null); setError(String(e)) }
    })
    return () => controller.abort()
  }, [])

  async function logout(all = false) {
    try {
      await accountRequest(all ? 'account/revoke' : 'account/logout', {})
      notifyOtherTabs()
      location.replace('/')
    } catch { window.alert('Sign out failed. Retry when connected.') }
  }
  async function saveProfile(event: FormEvent<HTMLFormElement>) {
    event.preventDefault()
    if (!user || busy) return
    const data = new FormData(event.currentTarget)
    setBusy(true)
    setError('')
    try {
      const { name, email } = await accountRequest<Pick<Principal, 'name' | 'email'>>('account/profile',
        { name: data.get('name'), email: data.get('email') })
      setUser({ ...user, name, email })
      channelRef.current?.postMessage({ type: 'profile', id: user.id, name })
      setEditing(false)
      setSaved(true)
    } catch (e) { setError(e instanceof Error ? e.message : String(e)) }
    finally { setBusy(false) }
  }
  async function submit(event: FormEvent<HTMLFormElement>) {
    event.preventDefault()
    if (busy) return
    const data = Object.fromEntries(new FormData(event.currentTarget))
    setBusy(true)
    setError('')
    try {
      if (user) {
        if (data.password !== data.confirm) throw new Error('Passwords do not match')
        const result = await accountRequest<{ ok: boolean }>('account/password', { old: data.old, password: data.password })
        if (!result.ok) throw new Error('Password change was not confirmed')
        setChanging(false)
        setUser(null)
        setChanged(true)
        notifyOtherTabs()
      } else {
        const response = await fetch('/api/account/login', { method: 'POST', headers, signal: AbortSignal.timeout(30000),
          body: JSON.stringify({ ...data, remember: !!data.remember }) })
        if (!response.ok) throw new Error((await response.json()).error || 'Login failed')
        notifyOtherTabs()
        const session = await fetch('/api/session', { headers, cache: 'no-store', signal: AbortSignal.timeout(30000) })
        if (!session.ok) throw new Error('Session check failed')
        const { principal, tab } = await session.json()
        bindPasswordSession(tab)
        setUser(principal)
      }
    } catch (e) { setError(e instanceof Error ? e.message : String(e)) }
    finally { setBusy(false) }
  }
  if (user === undefined) return <LinearProgress />
  if (user && !user.reset && !profile) {
    if (location.pathname === '/admin') return user.admin
      ? <Suspense fallback={<LinearProgress />}><Administration logout={() => void logout()} /></Suspense>
      : <Alert severity="error">Administrator access required. <a href="/">Workspace</a></Alert>
    return <AccountContext.Provider value={user}>
      <LogoutContext.Provider value={() => void logout()}>
        <WorkspaceUsageProvider>{children}</WorkspaceUsageProvider>
      </LogoutContext.Provider>
    </AccountContext.Provider>
  }
  return <Box sx={{ height: '100dvh', overflow: 'auto', bgcolor: '#eef2f8', p: 3 }}>
    <Paper elevation={3} sx={{ maxWidth: 430, mx: 'auto', mt: '6vh', p: 4, borderTop: '4px solid #26497a' }}>
      {user && !user.reset && !changing ? <Stack spacing={2}>
        <Typography variant="overline" color="primary">DVBFixer · My account</Typography>
        <Typography variant="h5" sx={{ overflowWrap: 'anywhere' }}>{user.name || user.id}</Typography>
        <Typography color="text.secondary">@{user.id} · {user.admin ? 'Administrator' : 'User'}</Typography>
        {editing ? <Stack component="form" spacing={2} onSubmit={saveProfile}>
          <TextField name="name" label="Display name" defaultValue={user.name} slotProps={{ htmlInput: { maxLength: 128 } }} />
          <TextField name="email" label="Contact email" type="email" defaultValue={user.email}
            slotProps={{ htmlInput: { maxLength: 254 } }} helperText="Optional. Your username stays the same." />
          {error && <Alert severity="error">{error}</Alert>}
          <Stack direction="row" spacing={1}>
            <Button type="submit" variant="contained" disabled={busy}>Save profile</Button>
            <Button disabled={busy} onClick={() => { setEditing(false); setError('') }}>Cancel</Button>
          </Stack>
        </Stack> : <>
          {saved && <Alert severity="success" onClose={() => setSaved(false)}>Profile saved.</Alert>}
          <Typography sx={{ overflowWrap: 'anywhere' }}>{user.email || 'No contact email'}</Typography>
          <Button variant="outlined" onClick={() => { setEditing(true); setSaved(false) }}>Edit profile</Button>
        </>}
        <AccountStorage revoke={() => void logout(true)} />
        <Button variant="outlined" disabled={editing} onClick={() => setChanging(true)}>Change password</Button>
        <Stack direction="row" flexWrap="wrap">
          <Button href="/">Workspace</Button>
          {user.admin && <Button href="/admin">Administration</Button>}
          <Button onClick={() => void logout()}>Sign out</Button>
        </Stack>
      </Stack> : <Stack key={user ? 'change' : 'login'} component="form" spacing={2} onSubmit={submit} aria-busy={busy}>
        <Typography variant="overline" color="primary">DVBFixer · OneQ</Typography>
        <Typography variant="h5">{user ? user.name || user.id : 'Sign in'}</Typography>
        {changed && <Alert severity="success">Password changed. Sign in with your new password.</Alert>}
        {user ? <>
          <Alert severity="info">{user.reset ? 'Set a new password before continuing.' : 'Changing your password signs out all sessions.'}</Alert>
          <TextField required name="old" type="password" label="Current password" autoComplete="current-password" />
        </> : <TextField required name="id" autoComplete="username" label="Username" autoFocus />}
        <TextField required name="password" type="password" label={user ? 'New password (12–256 characters)' : 'Password'}
          autoComplete={user ? 'new-password' : 'current-password'} />
        {user ? <TextField required type="password" name="confirm" label="Confirm new password" autoComplete="new-password" />
          : <FormControlLabel control={<Checkbox name="remember" />} label="Remember me for 30 days" />}
        {error && <Alert severity="error">{error}</Alert>}
        {busy && <LinearProgress />}
        <Button type="submit" variant="contained" disabled={busy}>
          {user ? (busy ? 'Changing password…' : 'Change password') : (busy ? 'Signing in…' : 'Sign in')}
        </Button>
        {user ? <Stack direction="row">{!user.reset && <Button disabled={busy} onClick={() => {
          setChanging(false)
          setError('')
        }}>Cancel</Button>}
          <Button disabled={busy} onClick={() => void logout()}>Sign out</Button></Stack>
          : <Typography variant="caption">Forgot your password? Contact your administrator.</Typography>}
      </Stack>}
    </Paper>
  </Box>
}
