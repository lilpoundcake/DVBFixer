import { useState } from 'react'
import { Alert, Button, Checkbox, Dialog, DialogActions, DialogContent, DialogTitle, FormControlLabel, MenuItem, Stack, TextField, Typography } from '@mui/material'
import { apiFetch } from '../lib/api-client'
import { useWorkspaceStore, type WorkspaceArtifact } from '../stores/workspaceStore'
import { useWorkspaceImportStore } from '../stores/workspaceImportStore'

export function FetchPdbDialog({ workspaceId, viewer, onOpen, onClose }: {
  workspaceId: string; viewer: string; onOpen: (artifact: WorkspaceArtifact) => Promise<void>; onClose: () => void
}) {
  const [input, setInput] = useState('')
  const [format, setFormat] = useState('cif')
  const [assembly, setAssembly] = useState('')
  const [open, setOpen] = useState(true)
  const [statuses, setStatuses] = useState<Record<string, string>>({})
  const [error, setError] = useState('')
  const busy = useWorkspaceImportStore(state => state.importing)
  const ids = [...new Set(input.toUpperCase().split(/[\s,]+/).filter(Boolean))]
  const invalid = ids.filter(id => !/^(?:[1-9][A-Z0-9]{3}|PDB_[A-Z0-9]{8})$/.test(id))
  const valid = ids.length > 0 && !invalid.length && (!assembly || /^[1-9]\d{0,3}$/.test(assembly))

  async function submit() {
    const workspace = useWorkspaceStore.getState()
    if (!valid || useWorkspaceImportStore.getState().importing || workspace.active?.id !== workspaceId) return
    useWorkspaceImportStore.setState({ importing: true })
    setStatuses({})
    setError('')
    const imported: WorkspaceArtifact[] = []
    try {
      await workspace.save()
      for (const id of ids) {
        if (useWorkspaceStore.getState().active?.id !== workspaceId) break
        setStatuses(current => ({ ...current, [id]: 'Downloading…' }))
        try {
          const response = await apiFetch(`/api/workspaces/${encodeURIComponent(workspaceId)}/fetch-pdb`, {
            method: 'POST', headers: { 'Content-Type': 'application/json' },
            body: JSON.stringify({ id, format, assembly: Number(assembly) }),
          })
          const body = await response.json()
          if (!response.ok) throw new Error(body.error || `HTTP ${response.status}`)
          imported.push(body)
          setStatuses(current => ({ ...current, [id]: 'Imported' }))
        } catch (reason) {
          const message = reason instanceof Error ? reason.message : String(reason)
          setStatuses(current => ({ ...current, [id]: message }))
        }
      }
      if (imported.length) {
        if (useWorkspaceStore.getState().active?.id === workspaceId) await workspace.reload()
        await workspace.refresh()
        if (useWorkspaceStore.getState().active?.id !== workspaceId) return
        if (open) await onOpen(imported[0])
        if (ids.length === 1) onClose()
      }
    } catch (reason) {
      setError(reason instanceof Error ? reason.message : String(reason))
    } finally {
      useWorkspaceImportStore.setState({ importing: false })
    }
  }

  return <Dialog open fullWidth maxWidth="xs" onClose={busy ? undefined : onClose}>
    <DialogTitle>Fetch from RCSB PDB</DialogTitle>
    <DialogContent>
      <Stack spacing={2} sx={{ pt: 1 }}>
        <TextField autoFocus multiline maxRows={4} label="PDB IDs" placeholder="1UBQ, 5GRJ, 8XJ0" disabled={busy}
          value={input} onChange={event => setInput(event.target.value)} error={!!invalid.length}
          helperText={invalid.length ? `Invalid ID: ${invalid.join(', ')}` : 'Separate entries with spaces, commas or new lines.'} />
        <TextField select label="Structure" disabled={busy} value={assembly === '' ? 'unit' : 'assembly'}
          onChange={event => setAssembly(event.target.value === 'unit' ? '' : '1')}>
          <MenuItem value="unit">Asymmetric unit</MenuItem><MenuItem value="assembly">Biological assembly</MenuItem>
        </TextField>
        {assembly !== '' && <TextField label="Assembly number" type="number" disabled={busy} value={assembly}
          slotProps={{ htmlInput: { min: 1, max: 9999 } }} onChange={event => setAssembly(event.target.value || '0')} />}
        <TextField select label="Format" disabled={busy} value={format} onChange={event => setFormat(event.target.value)}>
          <MenuItem value="cif">mmCIF (recommended)</MenuItem><MenuItem value="pdb">PDB (when available)</MenuItem>
        </TextField>
        <FormControlLabel control={<Checkbox disabled={busy} checked={open} onChange={event => setOpen(event.target.checked)} />}
          label={`Open ${ids.length > 1 ? 'first imported structure' : 'structure'} in viewer ${viewer}`} />
        {error && <Alert severity="error">{error}</Alert>}
        <div aria-live="polite">{Object.entries(statuses).map(([id, status]) =>
          <Typography key={id} variant="body2">{id} · {status}</Typography>)}</div>
      </Stack>
    </DialogContent>
    <DialogActions>
      <Button disabled={busy} onClick={onClose}>Close</Button>
      <Button variant="contained" disabled={!valid || busy} onClick={submit}>{busy ? 'Fetching…' : 'Fetch'}</Button>
    </DialogActions>
  </Dialog>
}
