import { useEffect, useRef, useState, type FormEvent, type ReactNode } from 'react'
import { Alert, Box, Button, Checkbox, FormControlLabel, LinearProgress, Paper, Stack, TextField, Typography } from '@mui/material'
import { AccountContext, LogoutContext } from '../hooks/useRestricted'
import { bindPasswordSession } from '../lib/api-client'
import { accountRequest, bytes } from '../lib/accounts'
import { Administration } from './Administration'

type Principal = { id: string; name: string; admin: boolean; reset: boolean }
type Details = { used: number; quota: number; projects: unknown[]; sessions: { created: number; until: number }[] }
const headers = { 'X-Dvb-Client': 'workspace', 'Content-Type': 'application/json' }

export function PasswordGate({ children }: { children: ReactNode }) {
  const [user, setUser] = useState<Principal | null>()
  const [details, setDetails] = useState<Details>()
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
    channel.onmessage = () => location.reload()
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
      if (profile && !principal.reset) setDetails(await accountRequest<Details>('account'))
    })().catch(e => {
      if (!controller.signal.aborted) { setUser(u => u || null); setError(String(e)) }
    })
    return () => controller.abort()
  }, [profile])

  async function logout(all = false) {
    try {
      await accountRequest(all ? 'account/revoke' : 'account/logout', {})
      notifyOtherTabs()
      location.replace('/')
    } catch { window.alert('Sign out failed. Retry when connected.') }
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
        setDetails(undefined)
        setUser(null)
        setChanged(true)
        notifyOtherTabs()
      } else {
        const response = await fetch('/api/account/login', { method: 'POST', headers, signal: AbortSignal.timeout(30000),
          body: JSON.stringify({ ...data, remember: !!data.remember }) })
        if (!response.ok) throw new Error((await response.json()).error || 'Login failed')
        notifyOtherTabs()
        location.reload()
      }
    } catch (e) { setError(e instanceof Error ? e.message : String(e)) }
    finally { setBusy(false) }
  }
  if (user === undefined) return <LinearProgress />
  if (user && !user.reset && !profile) {
    if (location.pathname === '/admin') return user.admin
      ? <Administration logout={() => void logout()} />
      : <Alert severity="error">Administrator access required. <a href="/">Workspace</a></Alert>
    return <AccountContext.Provider value={user}>
      <LogoutContext.Provider value={() => void logout()}>{children}</LogoutContext.Provider>
    </AccountContext.Provider>
  }
  return <Box sx={{ height: '100dvh', overflow: 'auto', bgcolor: '#eef2f8', p: 3 }}>
    <Paper elevation={3} sx={{ maxWidth: 430, mx: 'auto', mt: '6vh', p: 4, borderTop: '4px solid #26497a' }}>
      <Stack key={user ? 'change' : 'login'} component="form" spacing={2} onSubmit={submit} aria-busy={busy}>
        <Typography variant="overline" color="primary">DVBFixer · OneQ</Typography>
        <Typography variant="h5">{user ? user.name || user.id : 'Sign in'}</Typography>
        {changed && <Alert severity="success">Password changed. Sign in with your new password.</Alert>}
        {details && <>
          <Typography>{bytes(details.used)} of {bytes(details.quota)} · {details.projects.length} workspaces including trash</Typography>
          <LinearProgress variant="determinate" value={Math.min(100, details.used / Math.max(1, details.quota) * 100)} />
          <details><summary>{details.sessions.length} active sessions</summary>
            {details.sessions.map(s => <p key={s.created}>{new Date(s.created).toLocaleString()} – {new Date(s.until).toLocaleString()}</p>)}
            <Button onClick={() => void logout(true)}>Sign out everywhere</Button>
          </details>
        </>}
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
        {user ? <Stack direction="row">{!user.reset && <Button href="/">Workspace</Button>}
          <Button disabled={busy} onClick={() => void logout()}>Sign out</Button></Stack>
          : <Typography variant="caption">Forgot your password? Contact your administrator.</Typography>}
      </Stack>
    </Paper>
  </Box>
}
