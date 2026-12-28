import { Box, Button, LinearProgress, Typography } from '@mui/material'
import { bytes } from '../lib/accounts'
import { useWorkspaceImportStore, type Transfer } from '../stores/workspaceImportStore'
import { useWorkspaceStore } from '../stores/workspaceStore'

function TransferRow({ item }: { item: Transfer }) {
  const active = useWorkspaceStore(s => s.active)
  const busy = useWorkspaceImportStore(s => s.importing)
  const { cancel, retry } = useWorkspaceImportStore.getState()
  const { size, loaded, rate, status, name, started, finished } = item
  const percent = status === 'Uploading' && size ? Math.min(99, Math.floor(100 * loaded / size)) : undefined
  const canRetry = active?.id === item.workspaceId && active.effectiveRole !== 'reader'
  return <Box sx={{ py: 1, px: 1.5, borderBottom: 1, borderColor: 'divider', overflowWrap: 'anywhere' }}>
    <Box sx={{ display: 'flex', alignItems: 'center', gap: 1, flexWrap: 'wrap' }}>
      <Typography variant="body2" sx={{ flex: '1 1 120px' }}>{size === undefined ? 'Fetch PDB' : 'Upload'} · {name}</Typography>
      <Typography variant="caption" color={item.error ? 'error' : status === 'Completed' ? 'success.main' : 'text.secondary'}>
        {status}{percent !== undefined && ` · ${percent}%`}
      </Typography>
      {!finished && status !== 'Processing' && <Button color="error" variant="outlined" aria-label={`Cancel ${name}`}
        onClick={() => cancel(item.id)}>Cancel</Button>}
      {item.retrySource && <Button variant="outlined" disabled={busy || !canRetry}
        aria-label={`Retry ${name}`} onClick={() => retry(item.id)}>Retry</Button>}
    </Box>
    <Typography variant="caption" color="text.secondary">
      {item.workspaceName}
      {size !== undefined && ` · ${status === 'Completed' ? '' : `${bytes(loaded)} / `}${bytes(size)}`}
      {rate && percent !== undefined && size ? ` · ${bytes(rate)}/s · ~${Math.ceil((size - loaded) / rate)}s left` : ''}
      {finished && started && ` · ${((finished - started) / 1000).toFixed(1)}s`}
    </Typography>
    {!finished && status !== 'Queued' && <LinearProgress sx={{ my: 0.5 }} aria-label={`${name} ${status}`}
      variant={percent === undefined ? 'indeterminate' : 'determinate'} value={percent} />}
    {item.error && <Typography variant="body2" color="error">{item.error}</Typography>}
    {item.retrySource && !canRetry && <Typography variant="caption">Open the original writable workspace to retry.</Typography>}
  </Box>
}

export function ImportMonitor() {
  const transfers = useWorkspaceImportStore(s => s.transfers)
  const clear = useWorkspaceImportStore(s => s.clearFinished)
  if (!transfers.length) return null
  const active = transfers.filter(t => !t.finished)
  const history = transfers.filter(t => t.finished).sort((a, b) => b.finished! - a.finished!)
  const failed = history.filter(t => t.error).length
  return <Box component="section" aria-label="File transfers" sx={{ mb: 2 }}>
    <Box sx={{ display: 'flex', alignItems: 'center', justifyContent: 'space-between', flexWrap: 'wrap' }}>
      <Typography variant="subtitle2">File transfers · {active.length} active</Typography>
      {!!history.length && <Button onClick={clear}>Clear finished</Button>}
    </Box>
    {active.map(item => <TransferRow key={item.id} item={item} />)}
    {history.slice(0, 3).map(item => <TransferRow key={item.id} item={item} />)}
    {history.length > 3 && <details>
      <summary>Earlier transfers ({history.length - 3})</summary>
      {history.slice(3).map(item => <TransferRow key={item.id} item={item} />)}
    </details>}
    <Typography variant="caption" color={failed ? 'error' : 'text.secondary'}>
      This tab only · {history.length} finished · {failed} failed
    </Typography>
  </Box>
}
