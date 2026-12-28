import { useCallback, useEffect, useRef, useState } from 'react'
import Box from '@mui/material/Box'
import Button from '@mui/material/Button'
import ButtonGroup from '@mui/material/ButtonGroup'
import { FetchPdbDialog } from './FetchPdbDialog'
import CircularProgress from '@mui/material/CircularProgress'
import IconButton from '@mui/material/IconButton'
import RefreshIcon from '@mui/icons-material/Refresh'
import List from '@mui/material/List'
import ListItemButton from '@mui/material/ListItemButton'
import ListItemText from '@mui/material/ListItemText'
import Menu from '@mui/material/Menu'
import MenuItem from '@mui/material/MenuItem'
import TextField from '@mui/material/TextField'
import Dialog from '@mui/material/Dialog'
import DialogActions from '@mui/material/DialogActions'
import DialogContent from '@mui/material/DialogContent'
import DialogTitle from '@mui/material/DialogTitle'
import ToggleButton from '@mui/material/ToggleButton'
import ToggleButtonGroup from '@mui/material/ToggleButtonGroup'
import Tooltip from '@mui/material/Tooltip'
import Typography from '@mui/material/Typography'
import AddIcon from '@mui/icons-material/Add'
import CheckIcon from '@mui/icons-material/Check'
import ListIcon from '@mui/icons-material/List'
import FolderOpenIcon from '@mui/icons-material/FolderOpen'
import UploadFileIcon from '@mui/icons-material/UploadFile'
import ArrowUpwardIcon from '@mui/icons-material/ArrowUpward'
import ArrowDownwardIcon from '@mui/icons-material/ArrowDownward'
import DragIndicatorIcon from '@mui/icons-material/DragIndicator'
import ExpandMoreIcon from '@mui/icons-material/ExpandMore'
import ChevronRightIcon from '@mui/icons-material/ChevronRight'
import DownloadIcon from '@mui/icons-material/Download'
import { useStructureStore, type ViewerSlot } from '../stores/structureStore'
import { useWorkspaceStore, workspaceFileUrl, workspaceLoadGuard, type WorkspaceArtifact, type WorkspaceManifest } from '../stores/workspaceStore'
import { useSelectionStore } from '../stores/selectionStore'
import { reorderVisibleArtifacts } from '../lib/workspace-order'
import { structureMetaFromArtifact } from '../lib/workspace-metadata'
import { apiFetch, downloadApiBlob } from '../lib/api-client'
import { useWorkspaceImportStore } from '../stores/workspaceImportStore'
import { useCapabilities } from '../hooks/useRestricted'
import { UI, actionGroupSx, panelToolbarSx, workspaceRowColors, workspaceRunColors } from '../ui/layout'
import { ArtifactFileIdentity, LibraryName } from './ArtifactFileIdentity'
import { WorkspaceUsageBar } from './AccountStorage'
import { visibleWorkspaceArtifacts } from '../lib/artifact-presentation'
import { selectWorkspaceContextRow, selectWorkspaceRows, workspaceRowArtifactIds, workspaceRunRows, workspaceRunRowBands } from '../lib/workspace-run-groups'

export function ProjectLibrary({ mode = 'library' }: { mode?: 'library' | 'workspace' }) {
  const uploadRef = useRef<HTMLInputElement>(null)
  const features = useCapabilities()
  const renameInput = useRef<HTMLInputElement>(null)
  const importFiles = useWorkspaceImportStore(state => state.importFiles)
  const importing = useWorkspaceImportStore(state => state.importing)
  const [importAnchor, setImportAnchor] = useState<HTMLElement | null>(null)
  const [fetchWorkspace, setFetchWorkspace] = useState<string | null>(null)
  const workspaces = useWorkspaceStore(state => state.workspaces)
  const active = useWorkspaceStore(state => state.active)
  const loading = useWorkspaceStore(state => state.loading)
  const error = useWorkspaceStore(state => state.error)
  const refresh = useWorkspaceStore(state => state.refresh)
  const activate = useWorkspaceStore(state => state.activate)
  const createWorkspace = useWorkspaceStore(state => state.createWorkspace)
  const reorderWorkspaces = useWorkspaceStore(state => state.reorderWorkspaces)
  const updateWorkspace = useWorkspaceStore(state => state.update)
  const updateArtifactMetadata = useWorkspaceStore(state => state.updateArtifactMetadata)
  const saveWorkspace = useWorkspaceStore(state => state.save)
  const reloadWorkspace = useWorkspaceStore(state => state.reload)
  const discardActive = useWorkspaceStore(state => state.discardActive)
  const setTextPreview = useWorkspaceStore(state => state.setTextPreview)
  const [selectedArtifacts, setSelectedArtifacts] = useState<Set<string>>(new Set())
  const selectionAnchor = useRef<string | null>(null)
  const [loadTarget, setLoadTarget] = useState<ViewerSlot>('primary')
  const [contextMenu, setContextMenu] = useState<{ mouseX: number; mouseY: number; kind: 'workspace' | 'artifact' | 'run'; id: string; name: string } | null>(null)
  const [renameTarget, setRenameTarget] = useState<{ kind: 'workspace' | 'artifact'; id: string; name: string } | null>(null)
  const [renameDraft, setRenameDraft] = useState('')
  const [draggedWorkspace, setDraggedWorkspace] = useState<string | null>(null)
  const [draggedArtifact, setDraggedArtifact] = useState<string | null>(null)
  const [dropMarker, setDropMarker] = useState<{ kind: 'workspace' | 'artifact'; id: string; position: 'before' | 'after' } | null>(null)
  const [structuresOnly, setStructuresOnly] = useState(false)
  const [expandedRuns, setExpandedRuns] = useState<Set<string>>(new Set())
  const plugin = useStructureStore(state => state.plugin)
  const secondaryPlugin = useStructureStore(state => state.secondaryPlugin)
  const setFileName = useStructureStore(state => state.setFileName)
  const setSecondaryFileName = useStructureStore(state => state.setSecondaryFileName)
  const setMeta = useStructureStore(state => state.setMeta)
  const setLoading = useStructureStore(state => state.setLoading)
  const setError = useStructureStore(state => state.setError)
  const clearSelection = useSelectionStore(state => state.clearSelection)

  const loadArtifact = useCallback(async (workspace: WorkspaceManifest, artifact: WorkspaceArtifact, slot: ViewerSlot) => {
    const current = workspaceLoadGuard(workspace.id)
    if (!current()) return
    if (artifact.kind !== 'structure') {
      if (/\.(fasta|fa|faa|pir|aln|json|txt|html|csv|log|dat|top|itp|mdp|md|ya?ml|toml|xml|pml|py|sh|mol2|sdf)$/i.test(artifact.file)) {
        setTextPreview({ workspaceId: workspace.id, file: artifact.file, name: artifact.name })
        window.dispatchEvent(new Event('dvbfixer:open-text-viewer'))
      } else {
        await downloadApiBlob(workspaceFileUrl(workspace.id, artifact.file), artifact.file.split('/').pop() || artifact.name)
      }
      return
    }
    const target = slot === 'primary' ? plugin : secondaryPlugin
    if (!target) { setError(slot === 'primary' ? 'Open a 3D Structure tab first' : 'Open a 3D Structure (B) tab first'); return }
    setLoading(true); setError(null)
    if (slot === 'primary') clearSelection()
    try {
      const response = await apiFetch(workspaceFileUrl(workspace.id, artifact.file))
      if (!response.ok) throw new Error(`HTTP ${response.status}`)
      const text = await response.text()
      if (!current()) return
      await target.clear()
      if (!current()) return
      const data = await target.builders.data.rawData({ data: text, label: artifact.file })
      if (!current()) return
      const format = /\.(cif|mmcif)$/i.test(artifact.file) ? 'mmcif' : /\.gro$/i.test(artifact.file) ? 'gro' : 'pdb'
      const trajectory = await target.builders.structure.parseTrajectory(data, format)
      if (!current()) return
      await target.builders.structure.hierarchy.applyPreset(trajectory, 'default', {
        structure: { name: 'model', params: {} },
      })
      if (!current()) return
      if (slot === 'primary') {
        setMeta(structureMetaFromArtifact(artifact))
        setFileName(artifact.file)
        updateWorkspace({ primaryFile: artifact.file })
      } else {
        setSecondaryFileName(artifact.file)
        updateWorkspace({ secondaryFile: artifact.file })
      }
    } catch (reason: any) {
      if (current()) setError(`Failed to load ${artifact.name}: ${reason.message || String(reason)}`)
    } finally { setLoading(false) }
  }, [clearSelection, plugin, secondaryPlugin, setError, setFileName, setLoading, setMeta, setSecondaryFileName, setTextPreview, updateWorkspace])

  useEffect(() => { setSelectedArtifacts(new Set()); setExpandedRuns(new Set()); selectionAnchor.current = null }, [active?.id])

  const openWorkspace = useCallback(async (id: string) => {
    const workspace = await activate(id)
    const current = workspaceLoadGuard(id)
    const primary = workspace.artifacts.find(item => item.file === workspace.primaryFile)
    const secondary = workspace.artifacts.find(item => item.file === workspace.secondaryFile)
    if (primary) await loadArtifact(workspace, primary, 'primary')
    else { setFileName(null); if (plugin) await plugin.clear() }
    if (!current()) return
    if (secondary && secondaryPlugin) await loadArtifact(workspace, secondary, 'secondary')
    else { setSecondaryFileName(null); if (secondaryPlugin) await secondaryPlugin.clear() }
  }, [activate, loadArtifact, plugin, secondaryPlugin, setFileName, setSecondaryFileName])

  const removeContextItem = async (target: NonNullable<typeof contextMenu>) => {
    setContextMenu(null)
    setLoading(true); setError(null)
    try {
      if (target.kind !== 'workspace') {
        if (!active) return
        await saveWorkspace()
        const targetIds = target.kind === 'run' ? [...selectedArtifacts]
          : selectedArtifacts.has(target.id) ? [...selectedArtifacts] : [target.id]
        const artifacts = active.artifacts.filter(item => targetIds.includes(item.id))
        for (const artifact of artifacts) {
          const response = await apiFetch(`/api/workspaces/${encodeURIComponent(active.id)}/artifacts/${encodeURIComponent(artifact.id)}`, { method: 'DELETE' })
          if (!response.ok) {
            const body = await response.json().catch(() => ({}))
            throw new Error(body.error || `Delete failed for ${artifact.name}: HTTP ${response.status}`)
          }
        }
        if (artifacts.some(artifact => artifact.file === useStructureStore.getState().fileName)) {
          if (plugin) await plugin.clear()
          setFileName(null)
          clearSelection()
        }
        if (artifacts.some(artifact => artifact.file === useStructureStore.getState().secondaryFileName)) {
          if (secondaryPlugin) await secondaryPlugin.clear()
          setSecondaryFileName(null)
        }
        setSelectedArtifacts(new Set())
        selectionAnchor.current = null
        await reloadWorkspace()
        await refresh()
      } else {
        const wasActive = active?.id === target.id
        if (wasActive) await saveWorkspace()
        const response = await apiFetch(`/api/workspaces/${encodeURIComponent(target.id)}`, { method: 'DELETE' })
        if (!response.ok) {
          const body = await response.json().catch(() => ({}))
          throw new Error(body.error || `Delete failed: HTTP ${response.status}`)
        }
        if (wasActive) discardActive()
        await refresh()
        if (wasActive) {
          if (plugin) await plugin.clear()
          if (secondaryPlugin) await secondaryPlugin.clear()
          setFileName(null); setSecondaryFileName(null); clearSelection()
          const next = useWorkspaceStore.getState().workspaces[0]
          if (next) await openWorkspace(next.id)
          else await createWorkspace('Untitled workspace')
        }
      }
    } catch (reason: any) { setError(reason.message || String(reason)) }
    finally { setLoading(false) }
  }

  const renameContextItem = async (target: NonNullable<typeof renameTarget>, draft: string) => {
    const name = draft.trim()
    if (!name || name === target.name) return
    try {
      if (target.kind === 'artifact') {
        await updateArtifactMetadata(target.id, { name })
      } else {
        await saveWorkspace()
        const response = await apiFetch(`/api/workspaces/${encodeURIComponent(target.id)}/rename`, {
          method: 'PATCH', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify({ name }),
        })
        const body = await response.json().catch(() => ({}))
        if (!response.ok) throw new Error(body.error || `Rename failed: HTTP ${response.status}`)
        if (active?.id === target.id) await reloadWorkspace()
      }
      await refresh()
    } catch (reason: any) { setError(reason.message || String(reason)) }
  }

  const revealContextItem = async (target: NonNullable<typeof contextMenu>) => {
    setContextMenu(null)
    const workspaceId = target.kind === 'workspace' ? target.id : active?.id
    if (!workspaceId) return
    try {
      const response = await apiFetch(`/api/workspaces/${encodeURIComponent(workspaceId)}/reveal`, {
        method: 'POST', headers: { 'Content-Type': 'application/json', 'X-DVBfixer-Reveal': '1' },
        body: JSON.stringify(target.kind === 'artifact' ? { artifactId: target.id } : {}),
      })
      if (!response.ok) throw new Error((await response.json()).error || 'Could not open file manager')
    } catch (reason) { setError(reason instanceof Error ? reason.message : String(reason)) }
  }

  const downloadContextItem = async (target: NonNullable<typeof contextMenu>) => {
    let url: string
    let filename: string
    if (target.kind === 'workspace') {
      url = `/api/workspaces/${encodeURIComponent(target.id)}/download`
      filename = `${target.name.replace(/[^a-zA-Z0-9._-]+/g, '_') || 'workspace'}.tar.gz`
    } else {
      if (!active) return
      const artifact = target.kind === 'run'
        ? active.artifacts.find(item => item.file === `${target.id}/diagnostics.tar.gz`)
        : active.artifacts.find(item => item.id === target.id)
      if (!artifact) return
      url = workspaceFileUrl(active.id, artifact.file)
      filename = artifact.file.split('/').pop() || artifact.name
    }
    setContextMenu(null)
    try { await downloadApiBlob(url, filename) }
    catch (reason: any) { setError(reason.message || String(reason)) }
  }

  const moveWorkspace = async (draggedId: string, targetId: string, position: 'before' | 'after') => {
    if (draggedId === targetId) return
    const ids = workspaces.map(workspace => workspace.id)
    const from = ids.indexOf(draggedId)
    if (from < 0 || ids.indexOf(targetId) < 0) return
    const moved = ids.splice(from, 1)[0]
    const targetIndex = ids.indexOf(targetId)
    ids.splice(targetIndex + (position === 'after' ? 1 : 0), 0, moved)
    try { await reorderWorkspaces(ids) } catch (reason: any) { setError(reason.message || String(reason)) }
  }

  const moveArtifact = async (draggedId: string, targetId: string, position: 'before' | 'after') => {
    if (!active || draggedId === targetId) return
    const artifacts = [...active.artifacts]
    const from = artifacts.findIndex(artifact => artifact.id === draggedId)
    if (from < 0 || artifacts.findIndex(artifact => artifact.id === targetId) < 0) return
    const moved = artifacts.splice(from, 1)[0]
    const targetIndex = artifacts.findIndex(artifact => artifact.id === targetId)
    artifacts.splice(targetIndex + (position === 'after' ? 1 : 0), 0, moved)
    updateWorkspace({ artifacts })
    try { await useWorkspaceStore.getState().save() } catch (reason: any) { setError(reason.message || String(reason)) }
  }

  const allFiles = visibleWorkspaceArtifacts(active?.artifacts || [], false)
  const filtered = structuresOnly ? visibleWorkspaceArtifacts(allFiles, true) : allFiles
  const rows = workspaceRunRows(filtered, expandedRuns)
  const rowBands = workspaceRunRowBands(rows)
  const visibleArtifactIds = [...new Set(rows.flatMap(workspaceRowArtifactIds))]
  const selectRow = (index: number, modifiers: { shiftKey?: boolean; ctrlKey?: boolean; metaKey?: boolean }) => {
    const next = selectWorkspaceRows(rows, index, selectedArtifacts, selectionAnchor.current, modifiers)
    setSelectedArtifacts(next.selected)
    selectionAnchor.current = next.anchor
  }
  const selectContextRow = (index: number) => {
    const next = selectWorkspaceContextRow(rows, index, selectedArtifacts, selectionAnchor.current)
    setSelectedArtifacts(next.selected)
    selectionAnchor.current = next.anchor
  }

  const readOnly = active?.effectiveRole === 'reader'
  const menuRole = contextMenu?.kind === 'workspace'
    ? workspaces.find(item => item.id === contextMenu.id)?.effectiveRole : active?.effectiveRole
  const reorderSelected = async (direction: -1 | 1) => {
    if (!active || !selectedArtifacts.size) return
    updateWorkspace({
      artifacts: reorderVisibleArtifacts(
        active.artifacts,
        visibleArtifactIds,
        selectedArtifacts,
        direction,
      ),
    })
    await useWorkspaceStore.getState().save()
  }

  return <Box sx={{ height: '100%', minWidth: 0, minHeight: 0, display: 'flex', flexDirection: 'column' }}>
    <Box sx={{ ...panelToolbarSx, containerType: 'inline-size' }}>
      <Typography variant="caption" noWrap title={active?.name} sx={{ fontWeight: 700, textTransform: 'uppercase', letterSpacing: 1, minWidth: 0, flex: '1 1 0' }}>{mode === 'library' ? 'Workspace' : active?.name || 'Workspace'}</Typography>
      {mode === 'library' ? (
        <Tooltip title="New workspace"><IconButton aria-label="New workspace" size="small" sx={{ ml: 'auto' }} onClick={() => createWorkspace()}><AddIcon fontSize="small" /></IconButton></Tooltip>
      ) : <>
        <input ref={uploadRef} accept={features.attachments ? undefined : '.pdb'} hidden multiple type="file" onChange={event => {
          const files = Array.from(event.target.files || [])
          event.target.value = ''
          void importFiles(files)
        }} />
        <Box sx={actionGroupSx}>
          <Tooltip title="Choose the 3D viewer in which selected structures open. This does not switch workspaces.">
            <ToggleButtonGroup aria-label="Target 3D viewer" size="small" exclusive value={loadTarget} onChange={(_event, value) => value && setLoadTarget(value)}>
              <ToggleButton value="primary" title="Open selected structures in 3D viewer A" aria-label="Open selected structures in viewer A">A</ToggleButton>
              <ToggleButton value="secondary" disabled={!secondaryPlugin} title="Open selected structures in 3D viewer B (open the B tab first)" aria-label="Open selected structures in viewer B">B</ToggleButton>
            </ToggleButtonGroup>
          </Tooltip>
          <Tooltip title={active ? `Import files into ${active.name}` : 'Select a workspace to import files'}>
            <ButtonGroup variant="outlined" size="small" disabled={!active || active.effectiveRole === 'reader' || loading || importing}>
              <Button aria-label="Import files" sx={{ '@container (max-width: 250px)': {
                '&&': { minWidth: UI.controlHeight, px: 0 },
                '& .MuiButton-startIcon': { mr: 0 }, '& .import-label': { display: 'none' },
              } }}
                startIcon={<UploadFileIcon />}
                onClick={() => uploadRef.current?.click()}
              >
                <span className="import-label">Import</span>
              </Button>
              <Button aria-label="Import options" aria-haspopup="menu" aria-expanded={!!importAnchor}
                sx={{ '&&': { minWidth: UI.controlHeight, px: 0 } }} onClick={event => setImportAnchor(event.currentTarget)}>
                <ExpandMoreIcon fontSize="small" />
              </Button>
            </ButtonGroup>
          </Tooltip>
          <Menu anchorEl={importAnchor} open={!!importAnchor} onClose={() => setImportAnchor(null)}>
            <MenuItem onClick={() => { setImportAnchor(null); uploadRef.current?.click() }}>Local files…</MenuItem>
            {features.fetchPdb && <MenuItem onClick={() => { setImportAnchor(null); setFetchWorkspace(active?.id ?? null) }}>Fetch from PDB…</MenuItem>}
          </Menu>
          {active && fetchWorkspace === active.id && <FetchPdbDialog workspaceId={active.id}
            viewer={loadTarget === 'primary' ? 'A' : 'B'} onClose={() => setFetchWorkspace(null)}
            onOpen={artifact => loadArtifact(active, artifact, loadTarget)} />}
        </Box>
      </>}
    </Box>
    {error && <Typography variant="caption" color="error" sx={{ px: 1, py: 0.5 }}>{error}</Typography>}
    {loading && <CircularProgress size={16} sx={{ m: 1 }} />}
    {mode === 'library' && <List dense disablePadding sx={{ flex: 1, overflow: 'auto' }}>
      {workspaces.map((workspace, index) => <ListItemButton key={workspace.id} selected={active?.id === workspace.id} onClick={() => openWorkspace(workspace.id)}
        onDragOver={event => { event.preventDefault(); event.stopPropagation(); event.dataTransfer.dropEffect = 'move'; const rect = event.currentTarget.getBoundingClientRect(); setDropMarker({ kind: 'workspace', id: workspace.id, position: event.clientY < rect.top + rect.height / 2 ? 'before' : 'after' }) }}
        onDragLeave={event => { if (!event.currentTarget.contains(event.relatedTarget as Node | null)) setDropMarker(null) }}
        onDrop={event => { event.preventDefault(); event.stopPropagation(); const position = dropMarker?.kind === 'workspace' && dropMarker.id === workspace.id ? dropMarker.position : 'before'; if (draggedWorkspace) moveWorkspace(draggedWorkspace, workspace.id, position).catch(() => {}); setDraggedWorkspace(null); setDropMarker(null) }}
        onContextMenu={event => { event.preventDefault(); setContextMenu({ mouseX: event.clientX + 2, mouseY: event.clientY - 6, kind: 'workspace', id: workspace.id, name: workspace.name }) }}
        sx={{
          py: 0.2,
          '& .MuiListItemText-root': { my: 0.25 },
          bgcolor: active?.id === workspace.id ? workspaceRowColors.selected : index % 2 ? workspaceRowColors.stripe : workspaceRowColors.base,
          '&.Mui-selected': { bgcolor: workspaceRowColors.selected },
          '&.Mui-selected:hover': { bgcolor: workspaceRowColors.selectedHover },
          borderTop: '2px solid', borderBottom: '2px solid',
          borderTopColor: dropMarker?.kind === 'workspace' && dropMarker.id === workspace.id && dropMarker.position === 'before' ? 'primary.main' : 'transparent',
          borderBottomColor: dropMarker?.kind === 'workspace' && dropMarker.id === workspace.id && dropMarker.position === 'after' ? 'primary.main' : 'transparent',
        }}>
        <Box component="span" draggable onMouseDown={event => event.stopPropagation()}
          onClick={event => event.stopPropagation()}
          onDragStart={event => { event.stopPropagation(); event.dataTransfer.effectAllowed = 'move'; event.dataTransfer.setData('text/plain', workspace.id); setDraggedWorkspace(workspace.id) }}
          onDragEnd={event => { event.stopPropagation(); setDraggedWorkspace(null); setDropMarker(null) }}
          sx={{ display: 'inline-flex', cursor: 'grab', color: 'text.disabled', mr: 0.5, '&:active': { cursor: 'grabbing' } }}>
          <DragIndicatorIcon sx={{ fontSize: 16 }} />
        </Box>
        <FolderOpenIcon sx={{ fontSize: 16, mr: 1 }} />
        <ListItemText primary={<LibraryName name={workspace.name} />} secondary={`${workspace.artifactCount} files`} />
      </ListItemButton>)}
    </List>}
    {mode === 'workspace' && active && <>
      <Box role="toolbar" aria-label="Workspace files" sx={panelToolbarSx}>
        <Box sx={{ display: 'flex', alignItems: 'center', flexShrink: 0 }}>
          <Tooltip describeChild title={structuresOnly ? 'Show all files' : 'Show structures only'}>
            <Button size="small" variant={structuresOnly ? 'contained' : 'outlined'} aria-pressed={structuresOnly}
              startIcon={structuresOnly ? <CheckIcon /> : <ListIcon />}
              onClick={() => setStructuresOnly(only => !only)}>
              {structuresOnly ? `Structures only (${filtered.length}/${allFiles.length})` : `All files (${allFiles.length})`}
            </Button>
          </Tooltip>
        </Box>
        <Box role="group" aria-label="Selected files" sx={{ ...actionGroupSx, flexWrap: 'nowrap', flexShrink: 0, gap: 0.5 }}>
          {!!selectedArtifacts.size && <Typography variant="caption" color="primary" sx={{ whiteSpace: 'nowrap' }}>{selectedArtifacts.size} selected</Typography>}
          <Tooltip title="Move selected files up"><span><IconButton aria-label="Move selected files up" size="small" disabled={readOnly || !selectedArtifacts.size} onClick={() => reorderSelected(-1)}><ArrowUpwardIcon fontSize="inherit" /></IconButton></span></Tooltip>
          <Tooltip title="Move selected files down"><span><IconButton aria-label="Move selected files down" size="small" disabled={readOnly || !selectedArtifacts.size} onClick={() => reorderSelected(1)}><ArrowDownwardIcon fontSize="inherit" /></IconButton></span></Tooltip>
        </Box>
      </Box>
      <List dense disablePadding sx={{ flex: 1, overflow: 'auto' }}>
        {rows.map((row, index) => {
          const band = rowBands[index]
          const runColors = band.group === undefined ? undefined : workspaceRunColors[band.group]
          if (row.type === 'run') {
            const archive = row.files.find(file => file.file.endsWith('/diagnostics.tar.gz'))
            const selectedCount = row.files.filter(file => selectedArtifacts.has(file.id)).length
            const selected = selectedCount === row.files.length
            return <Box key={row.id} sx={{ display: 'flex', alignItems: 'center', bgcolor: runColors?.header,
              mt: index ? 1 : 0, borderTop: '1px solid', borderBottom: '1px solid',
              borderTopColor: runColors?.edge, borderBottomColor: runColors?.edge,
              borderLeft: '4px solid', borderLeftColor: runColors?.edge }}
              onContextMenu={event => {
                event.preventDefault()
                selectContextRow(index)
                setContextMenu({ mouseX: event.clientX + 2, mouseY: event.clientY - 6, kind: 'run', id: row.id, name: `${row.command} run` })
              }}>
            <Tooltip title={expandedRuns.has(row.id) ? 'Collapse run' : 'Expand run'}><IconButton
              aria-label={`${expandedRuns.has(row.id) ? 'Collapse' : 'Expand'} ${row.command} run`}
              aria-expanded={expandedRuns.has(row.id)} onClick={() => {
              setExpandedRuns(current => { const next = new Set(current); if (next.has(row.id)) next.delete(row.id); else next.add(row.id); return next })
            }}>
            {expandedRuns.has(row.id) ? <ExpandMoreIcon fontSize="small" /> : <ChevronRightIcon fontSize="small" />}
            </IconButton></Tooltip>
            <ListItemButton selected={selected} aria-pressed={selected}
              aria-label={`${row.command} run ${row.id.slice(5)}`} onClick={event => selectRow(index, event)}
              sx={{ minHeight: 32, minWidth: 0,
                '&.Mui-selected': { bgcolor: workspaceRowColors.selected },
                '&.Mui-selected:hover': { bgcolor: workspaceRowColors.selectedHover } }}>
            <ListItemText primary={`${row.command} · ${row.id.slice(5)}`}
              secondary={`${row.files.length} files${selectedCount ? ` · ${selectedCount} selected` : ''}${row.status ? ` · ${row.status.replaceAll('_', ' ')}` : ''}`}
              slotProps={{ primary: { noWrap: true, title: row.id, sx: { fontWeight: 700 } } }} />
          </ListItemButton>
          {archive && <Tooltip title="Download run diagnostics"><IconButton aria-label={`Download ${row.command} run diagnostics`}
            onClick={() => downloadApiBlob(workspaceFileUrl(active.id, archive.file), `${row.command}-${row.id.slice(5)}-diagnostics.tar.gz`)
              .catch(reason => setError(reason instanceof Error ? reason.message : String(reason)))}>
            <DownloadIcon fontSize="small" />
          </IconButton></Tooltip>}
          </Box>
          }
          const artifact = row.artifact
          return <ListItemButton key={artifact.id} selected={selectedArtifacts.has(artifact.id)} aria-pressed={selectedArtifacts.has(artifact.id)}
          onDragOver={event => { event.preventDefault(); event.stopPropagation(); event.dataTransfer.dropEffect = 'move'; const rect = event.currentTarget.getBoundingClientRect(); setDropMarker({ kind: 'artifact', id: artifact.id, position: event.clientY < rect.top + rect.height / 2 ? 'before' : 'after' }) }}
          onDragLeave={event => { if (!event.currentTarget.contains(event.relatedTarget as Node | null)) setDropMarker(null) }}
          onDrop={event => { event.preventDefault(); event.stopPropagation(); const position = dropMarker?.kind === 'artifact' && dropMarker.id === artifact.id ? dropMarker.position : 'before'; if (draggedArtifact) moveArtifact(draggedArtifact, artifact.id, position).catch(() => {}); setDraggedArtifact(null); setDropMarker(null) }}
           onClick={event => {
            selectRow(index, event)
            if (!event.shiftKey && !event.ctrlKey && !event.metaKey) {
            loadArtifact(active, artifact, loadTarget).catch(() => {})
          }
        }} sx={{
          pl: runColors ? 4 : 2,
          bgcolor: selectedArtifacts.has(artifact.id) ? workspaceRowColors.selected
            : runColors ? runColors.files[band.stripe] : band.stripe ? workspaceRowColors.stripe : workspaceRowColors.base,
          borderLeft: '4px solid', borderLeftColor: runColors?.edge || 'transparent',
          '&:hover': { bgcolor: workspaceRowColors.hover },
          '&.Mui-selected': { bgcolor: workspaceRowColors.selected },
          '&.Mui-selected:hover': { bgcolor: workspaceRowColors.selectedHover },
          borderTop: '2px solid', borderBottom: '2px solid',
          borderTopColor: dropMarker?.kind === 'artifact' && dropMarker.id === artifact.id && dropMarker.position === 'before' ? 'primary.main' : 'transparent',
          borderBottomColor: dropMarker?.kind === 'artifact' && dropMarker.id === artifact.id && dropMarker.position === 'after' ? 'primary.main' : 'transparent',
        }}
          onContextMenu={event => { event.preventDefault(); selectContextRow(index); setContextMenu({ mouseX: event.clientX + 2, mouseY: event.clientY - 6, kind: 'artifact', id: artifact.id, name: artifact.name }) }}>
          <Box component="span" draggable={!readOnly} onMouseDown={event => event.stopPropagation()}
            onClick={event => event.stopPropagation()}
            onDragStart={event => { event.stopPropagation(); event.dataTransfer.effectAllowed = 'move'; event.dataTransfer.setData('text/plain', artifact.id); setDraggedArtifact(artifact.id) }}
            onDragEnd={event => { event.stopPropagation(); setDraggedArtifact(null); setDropMarker(null) }}
            sx={{ display: 'inline-flex', cursor: 'grab', color: 'text.disabled', mr: 0.5, '&:active': { cursor: 'grabbing' } }}>
            <DragIndicatorIcon sx={{ fontSize: 16 }} />
          </Box>
          <ArtifactFileIdentity artifact={artifact} />
        </ListItemButton>})}
        {!active.artifacts.length && <Box sx={{ p: 2, textAlign: 'center' }}><Typography variant="caption" color="text.secondary">Import files to begin.</Typography></Box>}
      </List>
    </>}
    <Box sx={{ ...actionGroupSx, p: 1, width: '100%', boxSizing: 'border-box', justifyContent: 'flex-end',
      alignItems: 'flex-start', borderTop: 1, borderColor: 'divider' }}>
      <WorkspaceUsageBar workspace={mode === 'workspace' ? active?.id : undefined} />
      <Tooltip title="Refresh"><IconButton aria-label="Refresh" onClick={() => refresh()}><RefreshIcon fontSize="small" /></IconButton></Tooltip>
    </Box>
    <Menu open={!!contextMenu} onClose={() => setContextMenu(null)} anchorReference="anchorPosition"
      anchorPosition={contextMenu ? { top: contextMenu.mouseY, left: contextMenu.mouseX } : undefined}>
      {contextMenu?.kind !== 'run' && <MenuItem disabled={menuRole === 'reader'} onClick={() => {
        if (!contextMenu || contextMenu.kind === 'run') return
        setRenameTarget({ kind: contextMenu.kind, id: contextMenu.id, name: contextMenu.name })
        setRenameDraft(contextMenu.name)
        setContextMenu(null)
      }}>Rename</MenuItem>}
      {features.reveal && contextMenu && contextMenu.kind !== 'run' && ['localhost', '127.0.0.1', '[::1]'].includes(window.location.hostname) &&
        <MenuItem onClick={() => revealContextItem(contextMenu)}>
          {navigator.platform.startsWith('Mac') ? 'Show in Finder' :
            navigator.platform.startsWith('Win') ? 'Show in File Explorer' : 'Show in File Manager'}
        </MenuItem>}
      <MenuItem disabled={contextMenu?.kind === 'run' && !active?.artifacts.some(item => item.file === `${contextMenu.id}/diagnostics.tar.gz`)}
        onClick={() => contextMenu && downloadContextItem(contextMenu)}>
        {contextMenu?.kind === 'run' ? 'Download diagnostics' : `Download${contextMenu?.kind === 'workspace' ? ' archive' : ''}`}
      </MenuItem>
      <MenuItem disabled={contextMenu?.kind === 'workspace' ? menuRole !== 'owner' : readOnly}
        onClick={() => contextMenu && removeContextItem(contextMenu)}>Move {contextMenu?.kind === 'workspace' ? 'workspace' : contextMenu && (contextMenu.kind === 'run' || selectedArtifacts.has(contextMenu.id)) && selectedArtifacts.size > 1 ? `${selectedArtifacts.size} selected files` : 'file'} to trash</MenuItem>
    </Menu>
    <Dialog open={!!renameTarget} onClose={() => setRenameTarget(null)} fullWidth maxWidth="xs"
      slotProps={{ transition: { onEnter: () => {
        // Let the closing menu release its focus trap before accepting keystrokes.
        queueMicrotask(() => { renameInput.current?.focus(); renameInput.current?.select() })
      } } }}>
      <DialogTitle>Rename {renameTarget?.kind}</DialogTitle>
      <DialogContent>
        <TextField inputRef={renameInput} fullWidth size="small" label="Name" value={renameDraft}
          onChange={event => setRenameDraft(event.target.value)} sx={{ mt: 1 }}
          onKeyDown={event => {
            if (event.key !== 'Enter' || !renameTarget) return
            renameContextItem(renameTarget, renameDraft).finally(() => setRenameTarget(null))
          }} />
      </DialogContent>
      <DialogActions>
        <Button onClick={() => setRenameTarget(null)}>Cancel</Button>
        <Button variant="contained" disabled={!renameDraft.trim()} onClick={() => {
          if (!renameTarget) return
          renameContextItem(renameTarget, renameDraft).finally(() => setRenameTarget(null))
        }}>Rename</Button>
      </DialogActions>
    </Dialog>
  </Box>
}

export function WorkspacePanel() {
  return <ProjectLibrary mode="workspace" />
}
