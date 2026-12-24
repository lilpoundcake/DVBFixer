import { useCallback, useEffect, useMemo, useRef, useState, type MouseEvent as ReactMouseEvent, type ReactNode } from 'react'
import Alert from '@mui/material/Alert'
import { useCpu } from '../hooks/useRestricted'
import Box from '@mui/material/Box'
import Button from '@mui/material/Button'
import Checkbox from '@mui/material/Checkbox'
import { Dialog, DialogTitle, DialogContent, DialogActions } from '@mui/material'
import EditIcon from '@mui/icons-material/EditOutlined'
import CheckIcon from '@mui/icons-material/Check'
import CloseIcon from '@mui/icons-material/Close'
import CircularProgress from '@mui/material/CircularProgress'
import LinearProgress from '@mui/material/LinearProgress'
import FormControl from '@mui/material/FormControl'
import IconButton from '@mui/material/IconButton'
import InputLabel from '@mui/material/InputLabel'
import MenuItem from '@mui/material/MenuItem'
import Select from '@mui/material/Select'
import Tab from '@mui/material/Tab'
import Tabs from '@mui/material/Tabs'
import TextField from '@mui/material/TextField'
import Tooltip from '@mui/material/Tooltip'
import Typography from '@mui/material/Typography'
import AddIcon from '@mui/icons-material/Add'
import ArrowUpwardIcon from '@mui/icons-material/ArrowUpward'
import ArrowDownwardIcon from '@mui/icons-material/ArrowDownward'
import DeleteIcon from '@mui/icons-material/DeleteOutlined'
import RedoIcon from '@mui/icons-material/Redo'
import UndoIcon from '@mui/icons-material/Undo'
import AccountTreeIcon from '@mui/icons-material/AccountTree'
import LinkIcon from '@mui/icons-material/Link'
import LinkOffIcon from '@mui/icons-material/LinkOff'
import { useStructureStore } from '../stores/structureStore'
import { useWorkspaceStore, workspaceFileUrl } from '../stores/workspaceStore'
import { useSelectionStore } from '../stores/selectionStore'
import { alignmentColumnsForResidues, alignmentColumnsToSpans, comparisonToReference, consensusFor, maskColumns, paintColumns } from '../lib/homology-alignment'
import { bestMatchingChainId, chainIdentityLabel, moveTemplate, orderAlignmentGroups, targetSequences } from '../lib/homology-templates'
import { residueClass, RESIDUE_CLASS_COLORS } from '../lib/residue-codes'
import { apiFetch } from '../lib/api-client'
import { structureMetaFromArtifact } from '../lib/workspace-metadata'
import { anchorRefinementNotices, jobErrorSummary, outputErrors } from '../lib/tool-output'
import { diffusionSeedError } from '../lib/diffusion-seeds'
import { isActiveManagedJob, managedJobProgress, managedJobStatusLabel } from '../lib/managed-jobs'
import { DiffusionSeedOutcomes } from './DiffusionSeedOutcomes'
import { RunStructureInspection } from './RunStructureInspection'
import { useHomologyJob } from '../hooks/useHomologyJob'
import { ALIGNMENT_LABEL_WIDTH, alignmentCellSx, alignmentRowActionsSx, alignmentSelectionSx } from '../ui/alignment'
import {
  workflowToolbarSx as homologyToolbarSx, panelToolbarSx as projectToolbarSx,
  workflowControlSx as toolbarControlSx, commandInputSx as targetSourceControlSx,
  actionTooltipWrapperSx as toolbarTooltipWrapperSx, primaryActionSx, compactIconButtonSx,
  actionGroupSx, formActionRowSx, inlineActionSx, labelledFieldRowsSx, sequenceRecordRowSx, wideControlSx, workflowContentSx, workflowStageSx,
} from '../ui/layout'

interface TemplateSelection {
  id: string
  file: string
  chain: string
  targetChain: string
  label?: string
  fittedFile?: string
}
interface AlignmentSpan { start: number; end: number }
interface AlignmentRow {
  id: string
  kind: 'target' | 'template'
  sequence: string
  templateId?: string
}
interface AlignmentGroup {
  chainId: string
  rows: AlignmentRow[]
  masks: Record<string, AlignmentSpan[]>
  maskModes?: Record<string, 'all' | 'ranges' | 'none'>
}
interface HomologyProject {
  version: 1
  id: string
  name: string
  targetFasta: string
  templates: TemplateSelection[]
  engine: 'mafft' | 'muscle' | 'clustalo'
  alignmentGroups: AlignmentGroup[]
  structuralAlignment?: string | Record<string, string>
  modelOptions: Record<string, string | number | boolean>
  createdAt: string
  updatedAt: string
}
interface ProjectSummary { id: string; name: string; updatedAt: string }
type AlignmentEdit = Pick<HomologyProject, 'templates' | 'alignmentGroups'>
interface EngineStatus { available: boolean; path: string | null }
interface ParsedChain { id: string; length: number; sequence: string }

// All four workflow stages share the application's toolbar/control geometry.


function targetChainIds(fasta: string): string[] {
  return fasta.split(/\r?\n/)
    .filter(line => line.trim().startsWith('>'))
    .map(line => line.trim().slice(1).split(/\s+/)[0])
    .filter(Boolean)
}

function cloneGroups(groups: AlignmentGroup[]): AlignmentGroup[] {
  return JSON.parse(JSON.stringify(groups)) as AlignmentGroup[]
}

function AlignmentCells({ label, sequence, annotation = false }: { label: ReactNode; sequence: string; annotation?: boolean }) {
  return <Box sx={{ display: 'flex', alignItems: 'center', minWidth: 'max-content', mb: annotation ? 0.15 : 0.5 }}>
    <Box sx={{ position: 'sticky', left: 0, zIndex: 3, bgcolor: 'background.paper', width: ALIGNMENT_LABEL_WIDTH, flexShrink: 0, px: 1, overflow: 'hidden' }}>
      <Typography variant="caption" color="text.secondary">{label}</Typography>
    </Box>
    {Array.from(sequence).map((character, column) => <Box key={column} sx={{ width: 16, height: annotation ? 13 : 18, display: 'flex', alignItems: 'center', justifyContent: 'center', lineHeight: 1, textAlign: 'center', fontSize: annotation ? 9 : 12, fontWeight: character === '*' ? 800 : 400, color: character === '*' ? 'primary.main' : 'text.secondary' }}>{character}</Box>)}
  </Box>
}

export function HomologyPanel() {
  const cpu = useCpu()
  const [project, setProject] = useState<HomologyProject | null>(null)
  const [projects, setProjects] = useState<ProjectSummary[]>([])
  const [engines, setEngines] = useState<Record<string, EngineStatus>>({})
  const [chainsByFile, setChainsByFile] = useState<Record<string, ParsedChain[]>>({})
  const [targetSource, setTargetSource] = useState('')
  const [parsePreview, setParsePreview] = useState<Array<{ id: string; sequence: string; length: number; selected: boolean }>>([])
  const [activeTargetChain, setActiveTargetChain] = useState('')
  const [selectionSyncEnabled, setSelectionSyncEnabled] = useState(true)
  const [tab, setTab] = useState(0)
  const [busy, setBusy] = useState('')
  const [error, setError] = useState('')
  const [message, setMessage] = useState('')
  const [modelWarnings, setModelWarnings] = useState<string[]>([])
  const [modelErrors, setModelErrors] = useState<string[]>([])
  const [saved, setSaved] = useState(true)
  const [anchors, setAnchors] = useState<Record<string, number>>({})
  const [activeColumn, setActiveColumn] = useState(0)
  const anchorAt = (id: string, column: number) => {
    setAnchors(previous => ({ ...previous, [id]: column }))
    setActiveColumn(column)
  }
  const [undo, setUndo] = useState<AlignmentEdit[]>([])
  const [redo, setRedo] = useState<AlignmentEdit[]>([])
  const alignmentImportRef = useRef<HTMLInputElement>(null)
  const [nameDraft, setNameDraft] = useState<string | null>(null)
  const [newName, setNewName] = useState<string | null>(null)
  const [preview, setPreview] = useState<{ row: AlignmentRow; columns: Set<number> } | null>(null)
  const alignmentDragRef = useRef<{ row: AlignmentRow; move: (column: number) => void; finish: () => void } | null>(null)
  const projectRequestRef = useRef(0)
  const primaryFile = useStructureStore(state => state.fileName)
  const primaryChain = useStructureStore(state => state.activeChainId)

  useEffect(() => {
    const stopDrag = () => {
      alignmentDragRef.current?.finish()
      alignmentDragRef.current = null
      setPreview(null)
    }
    const cancel = () => { alignmentDragRef.current = null; setPreview(null) }
    window.addEventListener('mouseup', stopDrag)
    window.addEventListener('blur', cancel)
    return () => {
      window.removeEventListener('mouseup', stopDrag)
      window.removeEventListener('blur', cancel)
      alignmentDragRef.current = null
    }
  }, [])
  const plugin = useStructureStore(state => state.plugin)
  const setFileName = useStructureStore(state => state.setFileName)
  const selected3dResidues = useSelectionStore(state => state.selectedResidues)
  const activeWorkspace = useWorkspaceStore(state => state.active)
  const activeWorkspaceId = activeWorkspace?.id || ''
  const homologyJob = useHomologyJob(activeWorkspaceId, project?.id || '')
  const homologyProgress = homologyJob.job ? managedJobProgress(homologyJob.job) : null
  const modelDiffusion = homologyJob.job?.diffusion
  const reloadWorkspace = useWorkspaceStore(state => state.reload)
  const updateWorkspaceToolState = useWorkspaceStore(state => state.updateToolState)
  const artifacts = (activeWorkspace?.artifacts || []).filter(entry => !entry.hidden).map(entry => ({ file: entry.file, name: entry.name, kind: entry.kind }))

  useEffect(() => { setModelWarnings([]); setModelErrors([]); setMessage('') }, [project?.id, activeWorkspaceId])

  useEffect(() => {
    const job = homologyJob.job
    if (!job) return
    if (isActiveManagedJob(job)) { setModelWarnings([]); setModelErrors([]); setMessage(''); return }
    const controller = new AbortController()
    void Promise.all([job.stdoutLog, job.stderrLog].map(async file => {
      const response = await apiFetch(workspaceFileUrl(job.workspaceId, file), { cache: 'no-store', signal: controller.signal })
      if (!response.ok) throw new Error(`Cannot read Homology log: HTTP ${response.status}`)
      return response.text()
    })).then(([stdout, stderr]) => {
      if (controller.signal.aborted) return
      setModelWarnings(anchorRefinementNotices(stdout, stderr))
      setModelErrors(outputErrors(stdout, stderr))
      setMessage(job.status === 'cancelled' ? 'Homology cancelled; diagnostics retained.'
        : job.status === 'failed' ? `Homology failed: ${job.error ? jobErrorSummary(job.error) : 'inspect the retained logs'}`
          : job.modelStatus === 'validation_failed' ? 'Rejected candidates retained for inspection, not accepted for use.'
            : `Model complete: ${job.outputFile || 'inspect the retained run reports'}`)
      void reloadWorkspace()
    }).catch(reason => { if (!controller.signal.aborted) setError(reason.message || String(reason)) })
    return () => controller.abort()
  }, [homologyJob.job, reloadWorkspace])

  const refreshProjects = useCallback(async () => {
    if (!activeWorkspaceId) { setProjects([]); return }
    const workspaceId = activeWorkspaceId
    const response = await apiFetch(`/api/homology/projects?workspaceId=${encodeURIComponent(activeWorkspaceId)}`, { cache: 'no-store' })
    if (!response.ok) throw new Error(`Projects: HTTP ${response.status}`)
    const list = await response.json() as ProjectSummary[]
    if (useWorkspaceStore.getState().active?.id !== workspaceId) return
    setProjects(list)
    return list
  }, [activeWorkspaceId])

  const loadProject = useCallback(async (id: string) => {
    const request = ++projectRequestRef.current
    const workspaceId = activeWorkspaceId
    setBusy('Loading project')
    try {
      if (!workspaceId) return
      const response = await apiFetch(`/api/homology/projects/${encodeURIComponent(id)}?workspaceId=${encodeURIComponent(workspaceId)}`, { cache: 'no-store' })
      const body = await response.json() as HomologyProject & { error?: string }
      if (!response.ok) throw new Error(body.error || `HTTP ${response.status}`)
      if (request !== projectRequestRef.current || useWorkspaceStore.getState().active?.id !== workspaceId) return
      setProject(body)
      setAnchors({})
      setActiveColumn(0)
      setUndo([])
      setRedo([])
      setSaved(true)
    } finally {
      if (request === projectRequestRef.current) setBusy('')
    }
  }, [activeWorkspaceId])

  const createProject = useCallback(async (name?: string) => {
    const request = ++projectRequestRef.current
    const workspaceId = activeWorkspaceId
    setBusy('Creating project')
    setError('')
    try {
      if (!workspaceId) return
      const response = await apiFetch('/api/homology/projects', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify({ workspaceId, name }) })
      const body = await response.json() as HomologyProject & { error?: string }
      if (!response.ok) throw new Error(body.error || `HTTP ${response.status}`)
      if (request !== projectRequestRef.current || useWorkspaceStore.getState().active?.id !== workspaceId) return
      setProject(body)
      setAnchors({})
      setActiveColumn(0)
      setUndo([])
      setRedo([])
      await refreshProjects()
      setSaved(true)
    } catch (reason: any) {
      setError(reason.message || String(reason))
    } finally {
      if (request === projectRequestRef.current) setBusy('')
    }
  }, [activeWorkspaceId, refreshProjects])

  useEffect(() => {
    const request = ++projectRequestRef.current
    setProject(null)
    setNameDraft(null)
    setNewName(null)
    setAnchors({})
    setActiveColumn(0)
    setProjects([])
    setChainsByFile({})
    if (!activeWorkspaceId) return
    refreshProjects()
      .then(async (list = []) => {
        if (request !== projectRequestRef.current) return
        const preferred = (useWorkspaceStore.getState().active?.toolState?.homology as any)?.projectId
        const selected = list.find(item => item.id === preferred) || list[0]
        if (selected) await loadProject(selected.id)
        else await createProject()
      })
      .catch(reason => { if (request === projectRequestRef.current) setError(reason.message || String(reason)) })
    return () => { projectRequestRef.current = request + 1 }
  }, [activeWorkspaceId, createProject, loadProject, refreshProjects])

  useEffect(() => {
    const state = activeWorkspace?.toolState?.homology as any
    setTab(typeof state?.tab === 'number' ? state.tab : 0)
    setActiveTargetChain(state?.activeTargetChain || '')
    setSelectionSyncEnabled(state?.selectionSyncEnabled !== false)
  // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [activeWorkspaceId])

  useEffect(() => {
    if (!activeWorkspace || !project) return
    updateWorkspaceToolState('homology', { projectId: project.id, tab, activeTargetChain, selectionSyncEnabled })
  // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [project?.id, tab, activeTargetChain, selectionSyncEnabled])

  useEffect(() => {
    apiFetch('/api/homology/engines', { cache: 'no-store' })
      .then(response => response.ok ? response.json() : {})
      .then((status: Record<string, EngineStatus>) => setEngines(status))
      .catch(() => setEngines({}))
  }, [])

  useEffect(() => {
    if (!project || saved) return
    let current = true
    const timer = window.setTimeout(async () => {
      try {
        const response = await apiFetch(`/api/homology/projects/${encodeURIComponent(project.id)}`, {
          method: 'PUT', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify({ ...project, workspaceId: activeWorkspaceId }),
        })
        if (!response.ok) throw new Error(`Autosave: HTTP ${response.status}`)
        if (!current) return
        setSaved(true)
        refreshProjects().catch(() => {})
      } catch (reason: any) {
        setError(reason.message || String(reason))
      }
    }, 700)
    return () => { current = false; window.clearTimeout(timer) }
  }, [activeWorkspaceId, project, refreshProjects, saved])

  const update = useCallback((patch: Partial<HomologyProject>) => {
    // Earlier alignment snapshots cannot restore a changed set of template inputs.
    if ((patch.templates && !patch.alignmentGroups) || patch.targetFasta !== undefined) {
      setUndo([])
      setRedo([])
    }
    setProject(current => current ? { ...current, ...patch } : current)
    setSaved(false)
  }, [])

  const targetChains = useMemo(() => targetChainIds(project?.targetFasta || ''), [project?.targetFasta])
  const targetSequenceByChain = useMemo(
    () => targetSequences(project?.targetFasta || ''),
    [project?.targetFasta],
  )
  const visibleTemplates = useMemo(
    () => (project?.templates || []).filter(template => template.targetChain === activeTargetChain),
    [activeTargetChain, project?.templates],
  )
  const targetSourceSupported = /\.(pdb|cif|mmcif|fasta|fa|faa|pir|aln|txt)$/i.test(targetSource)

  useEffect(() => {
    if (!activeTargetChain || !targetChains.includes(activeTargetChain)) setActiveTargetChain(targetChains[0] || '')
  }, [activeTargetChain, targetChains])

  const fetchChains = useCallback(async (file: string): Promise<ParsedChain[]> => {
    const workspaceId = activeWorkspaceId
    if (!workspaceId || !file) return []
    if (chainsByFile[file]) return chainsByFile[file]
    const response = await apiFetch('/api/homology/chains', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify({ workspaceId, file }) })
    const body = await response.json() as ParsedChain[] & { error?: string }
    if (!response.ok) throw new Error((body as any).error || `HTTP ${response.status}`)
    if (useWorkspaceStore.getState().active?.id !== workspaceId) return []
    setChainsByFile(current => ({ ...current, [file]: body }))
    return body
  }, [activeWorkspaceId, chainsByFile])

  useEffect(() => {
    for (const template of project?.templates || []) fetchChains(template.file).catch(() => {})
  }, [fetchChains, project?.templates])

  const addTemplate = async () => {
    if (!project) return
    const activeIsWorkspaceStructure = !!primaryFile && artifacts.some(
      item => item.file === primaryFile && item.kind === 'structure',
    )
    const file = activeIsWorkspaceStructure ? primaryFile : ''
    let chain = activeIsWorkspaceStructure ? primaryChain || '' : ''
    if (file) {
      try {
        const chains = await fetchChains(file)
        chain = bestMatchingChainId(
          chains,
          targetSequenceByChain[activeTargetChain] || '',
          chain,
        )
      } catch (reason: any) {
        setError(reason.message || String(reason))
        chain = ''
      }
    }
    const template: TemplateSelection = {
      id: crypto.randomUUID(), file, chain, targetChain: activeTargetChain || targetChains[0] || '',
    }
    update({ templates: [...project.templates, template] })
  }

  const updateTemplate = (id: string, patch: Partial<TemplateSelection>) => {
    if (!project) return
    update({ templates: project.templates.map(template => template.id === id ? { ...template, ...patch } : template) })
  }

  const parseTargetSource = async () => {
    if (!activeWorkspace || !project || !targetSource) return
    setBusy('Parsing sequence')
    setError('')
    try {
      const response = await apiFetch('/api/homology/parse-sequence', {
        method: 'POST', headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ workspaceId: activeWorkspace.id, file: targetSource }),
      })
      const body = await response.json() as { records?: Array<{ id: string; sequence: string; length: number }>; error?: string }
      if (!response.ok || !body.records?.length) throw new Error(body.error || 'No protein sequences detected')
      const records = body.records.map(record => ({ ...record, selected: true }))
      setParsePreview(records)
      update({ targetFasta: records.map(record => `>${record.id}\n${record.sequence}\n`).join(''), alignmentGroups: [] })
      setMessage(`Parsed ${records.length} target sequence(s) from ${targetSource}`)
    } catch (reason: any) { setError(reason.message || String(reason)) } finally { setBusy('') }
  }

  const applyParsedTarget = () => {
    const records = parsePreview.filter(record => record.selected)
    if (!records.length) { setError('Select at least one parsed sequence'); return }
    if (records.some(record => !record.id.trim()) || new Set(records.map(record => record.id.trim())).size !== records.length) {
      setError('Parsed target IDs must be non-empty and unique'); return
    }
    update({ targetFasta: records.map(record => `>${record.id.trim()}\n${record.sequence}\n`).join(''), alignmentGroups: [] })
    setParsePreview([])
    setMessage(`Loaded ${records.length} target sequence(s) from ${targetSource}`)
  }

  const changeTemplateFile = async (template: TemplateSelection, file: string) => {
    try {
      const chains = await fetchChains(file)
      const chain = bestMatchingChainId(
        chains,
        targetSequenceByChain[template.targetChain] || '',
      )
      updateTemplate(template.id, { file, chain })
      if (project) update({ alignmentGroups: [] })
    } catch (reason: any) { setError(reason.message || String(reason)) }
  }

  const loadTemplateInPrimary = async (template: TemplateSelection) => {
    if (!activeWorkspace || !plugin || primaryFile === template.file) return
    const response = await apiFetch(workspaceFileUrl(activeWorkspace.id, template.file))
    if (!response.ok) throw new Error(`Unable to load template: HTTP ${response.status}`)
    await plugin.clear()
    const data = await plugin.builders.data.rawData({ data: await response.text(), label: template.file })
    const trajectory = await plugin.builders.structure.parseTrajectory(data, /\.(cif|mmcif)$/i.test(template.file) ? 'mmcif' : 'pdb')
    await plugin.builders.structure.hierarchy.applyPreset(trajectory, 'default', {
      structure: { name: 'model', params: {} },
    })
    const artifact = activeWorkspace.artifacts.find(item => item.file === template.file)
    if (artifact) useStructureStore.getState().setMeta(structureMetaFromArtifact(artifact))
    setFileName(template.file)
    useWorkspaceStore.getState().update({ primaryFile: template.file })
  }

  const selectTemplateColumns = async (groupIndex: number, row: AlignmentRow, column: number,
    ordered: number[], mode: 'all' | 'ranges' | 'none' = ordered.length ? 'ranges' : 'none') => {
    if (!project || row.kind !== 'template') return
    const next = cloneGroups(project.alignmentGroups)
    next[groupIndex].masks[row.id] = mode === 'ranges' ? alignmentColumnsToSpans(ordered) : []
    next[groupIndex].maskModes = { ...next[groupIndex].maskModes, [row.id]: mode }
    commitGroups(next)
    anchorAt(row.id, column)
    const template = project.templates.find(item => item.id === row.templateId)
    if (!template || !selectionSyncEnabled || !plugin || (!ordered.length && template.file !== primaryFile)) return
    try {
      await loadTemplateInPrimary(template)
      let residueIndex = 0
      const residues = ordered.map(alignmentColumn => {
        residueIndex = row.sequence.slice(0, alignmentColumn + 1).replace(/-/g, '').length
        return { chainId: template.chain, seqId: residueIndex }
      })
      useSelectionStore.getState().select(residues, 'sequence')
    } catch (reason: any) { setError(reason.message || String(reason)) }
  }

  const moveGap = (groupIndex: number, row: AlignmentRow, direction: -1 | 1) => {
    const column = anchors[row.id] ?? row.sequence.indexOf('-')
    const other = column + direction
    if (column < 0 || other < 0 || other >= row.sequence.length || row.sequence[column] !== '-' || row.sequence[other] === '-') return
    const chars = row.sequence.split(''); [chars[column], chars[other]] = [chars[other], chars[column]]
    editRow(groupIndex, row.id, chars.join(''))
    anchorAt(row.id, other)
  }

  const beginSelection = (groupIndex: number, row: AlignmentRow, original: Set<number>, start: number, event: ReactMouseEvent) => {
    if (event.button !== 0) return
    if (row.kind === 'target' || row.sequence[start] === '-') {
      anchorAt(row.id, start)
      return
    }
    const anchor = anchors[row.id] ?? start
    const additive = event.ctrlKey || event.metaKey || event.altKey
    let columns: number[] = []
    let end = start
    const move = (column: number) => {
      end = column
      columns = paintColumns(row.sequence, original, start, end, anchor, event.shiftKey, additive)
      setPreview({ row, columns: new Set(columns) })
    }
    const finish = () => { void selectTemplateColumns(groupIndex, row, end, columns) }
    move(start)
    if (event.type === 'click') { finish(); setPreview(null) }
    else alignmentDragRef.current = { row, move, finish }
  }

  const addGapColumn = (groupIndex: number, column: number) => {
    if (!project) return
    const next = cloneGroups(project.alignmentGroups)
    next[groupIndex].rows = next[groupIndex].rows.map(row => ({ ...row, sequence: `${row.sequence.slice(0, column)}-${row.sequence.slice(column)}` }))
    for (const key of Object.keys(next[groupIndex].masks)) next[groupIndex].masks[key] = next[groupIndex].masks[key].map(span => ({
      start: span.start >= column ? span.start + 1 : span.start,
      end: span.end > column ? span.end + 1 : span.end,
    }))
    commitGroups(next)
  }

  const removeGapColumn = (groupIndex: number, column: number) => {
    if (!project || !project.alignmentGroups[groupIndex].rows.every(row => row.sequence[column] === '-')) return
    const next = cloneGroups(project.alignmentGroups)
    next[groupIndex].rows = next[groupIndex].rows.map(row => ({ ...row, sequence: row.sequence.slice(0, column) + row.sequence.slice(column + 1) }))
    for (const key of Object.keys(next[groupIndex].masks)) next[groupIndex].masks[key] = next[groupIndex].masks[key].map(span => ({
      start: span.start > column ? span.start - 1 : span.start,
      end: span.end > column ? span.end - 1 : span.end,
    })).filter(span => span.end > span.start)
    commitGroups(next)
  }

  const callProjectAction = async (action: 'align' | 'salign') => {
    if (!project) return
    setBusy(action === 'align' ? 'Generating alignment' : 'Structural alignment')
    setError('')
    setMessage('')
    try {
      const response = await apiFetch(`/api/homology/${action}`, {
        method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify({ ...project, workspaceId: activeWorkspace?.id }),
      })
      const body = await response.json() as HomologyProject & { error?: string }
      if (!response.ok) throw new Error(body.error || `HTTP ${response.status}`)
      setProject(body)
      setSaved(true)
      if (action === 'align') { setTab(2); setUndo([]); setRedo([]) }
      setMessage(action === 'align' ? 'Alignment generated' : 'Templates were structurally fitted within each target-chain group')
    } catch (reason: any) {
      setError(reason.message || String(reason))
    } finally {
      setBusy('')
    }
  }

  const alignmentSnapshot = (current: HomologyProject): AlignmentEdit => ({
    templates: current.templates, alignmentGroups: cloneGroups(current.alignmentGroups),
  })

  const commitGroups = (next: AlignmentGroup[], templates?: TemplateSelection[]) => {
    if (!project) return
    setUndo(history => [...history.slice(-49), alignmentSnapshot(project)])
    setRedo([])
    update({ alignmentGroups: next, templates: templates ?? project.templates })
  }

  const editRow = (groupIndex: number, rowId: string, sequence: string) => {
    if (!project) return
    const original = project.alignmentGroups[groupIndex].rows.find(row => row.id === rowId)
    if (!original || sequence.replace(/-/g, '') !== original.sequence.replace(/-/g, '')) {
      setError('Alignment editing may move gaps but cannot change the underlying amino-acid sequence. Edit residues in Target instead.')
      return
    }
    setError('')
    const next = cloneGroups(project.alignmentGroups)
    next[groupIndex].rows = next[groupIndex].rows.map(row => row.id === rowId ? { ...row, sequence: sequence.toUpperCase() } : row)
    if ((next[groupIndex].maskModes?.[rowId] ?? (next[groupIndex].masks[rowId]?.length ? 'ranges' : 'all')) === 'ranges') {
      const oldColumns = new Set<number>()
      for (const span of next[groupIndex].masks[rowId] || []) for (let column = span.start; column < span.end; column++) oldColumns.add(column)
      const selectedOrdinals = new Set<number>()
      let ordinal = 0
      for (let column = 0; column < original.sequence.length; column++) {
        if (original.sequence[column] !== '-') { ordinal++; if (oldColumns.has(column)) selectedOrdinals.add(ordinal) }
      }
      const columns: number[] = []
      ordinal = 0
      for (let column = 0; column < sequence.length; column++) {
        if (sequence[column] !== '-') { ordinal++; if (selectedOrdinals.has(ordinal)) columns.push(column) }
      }
      const spans: AlignmentSpan[] = []
      for (const column of columns) {
        const last = spans[spans.length - 1]
        if (last?.end === column) last.end = column + 1
        else spans.push({ start: column, end: column + 1 })
      }
      next[groupIndex].masks[rowId] = spans
    }
    commitGroups(next)
  }

  const undoAlignment = () => {
    if (!project || !undo.length) return
    const previous = undo[undo.length - 1]
    setUndo(undo.slice(0, -1))
    setRedo(history => [...history, alignmentSnapshot(project)])
    update(previous)
  }

  const redoAlignment = () => {
    if (!project || !redo.length) return
    const next = redo[redo.length - 1]
    setRedo(redo.slice(0, -1))
    setUndo(history => [...history, alignmentSnapshot(project)])
    update(next)
  }

  const exportAlignment = () => {
    if (!project) return
    const text = project.alignmentGroups.flatMap(group => group.rows.map(row => (
      `>${group.chainId}|${row.id}\n${row.sequence}\n`
    ))).join('')
    const url = URL.createObjectURL(new Blob([text], { type: 'text/plain' }))
    const anchor = document.createElement('a')
    anchor.href = url
    anchor.download = `${project.name.replace(/[^a-zA-Z0-9_-]+/g, '_') || 'homology'}_alignment.fasta`
    anchor.click()
    URL.revokeObjectURL(url)
  }

  const importAlignment = async (file: File | undefined) => {
    if (!project || !file) return
    try {
      const imported = new Map<string, string>()
      let key = ''
      for (const raw of (await file.text()).split(/\r?\n/)) {
        const line = raw.trim()
        if (!line) continue
        if (line.startsWith('>')) {
          key = line.slice(1).split(/\s+/)[0]
          imported.set(key, '')
        } else if (key) imported.set(key, `${imported.get(key) || ''}${line.toUpperCase()}`)
      }
      const next = cloneGroups(project.alignmentGroups)
      for (const group of next) {
        for (const row of group.rows) {
          const sequence = imported.get(`${group.chainId}|${row.id}`)
          if (!sequence) throw new Error(`Imported alignment is missing ${group.chainId}|${row.id}`)
          if (sequence.replace(/-/g, '') !== row.sequence.replace(/-/g, '')) {
            throw new Error(`Imported alignment changes the ungapped sequence of ${row.id}`)
          }
          row.sequence = sequence
        }
        if (new Set(group.rows.map(row => row.sequence.length)).size !== 1) {
          throw new Error(`Imported rows for target chain ${group.chainId} have different lengths`)
        }
        group.masks = {}
        group.maskModes = Object.fromEntries(group.rows.filter(row => row.kind === 'template').map(row => [row.id, 'all']))
      }
      commitGroups(next)
    } catch (reason: any) {
      setError(reason.message || String(reason))
    } finally {
      if (alignmentImportRef.current) alignmentImportRef.current.value = ''
    }
  }

  const runModel = async () => {
    if (!project) return
    const backend = project.modelOptions['--backend'] === 'diffusion' ? 'diffusion' : 'modeller'
    setError('')
    setModelWarnings([])
    setModelErrors([])
    setMessage('')
    try {
      if (backend === 'diffusion') {
        const seedError = diffusionSeedError(project.modelOptions['--diffusion-seed'])
        if (seedError) throw new Error(seedError)
      }
      await homologyJob.start(project)
    } catch (reason: any) {
      setError(reason.message || String(reason))
    }
  }

  const setModelBackend = (backend: string) => {
    if (!project) return
    const options: Record<string, string | number | boolean> = {
      ...project.modelOptions,
      '--backend': backend,
    }
    if (backend === 'modeller') {
      delete options['--diffusion-model']
      delete options['--diffusion-seed']
      delete options['--diffusion-context']
      delete options['--diffusion-regenerate-covered']
      delete options['--diffusion-edit-flanks']
      delete options['--no-relax-anchors']
      delete options['--no-anchor-bfactor-weighting']
    }
    update({ modelOptions: options })
  }

  if (!project) return <Box sx={{ p: 2 }}><CircularProgress size={20} /> {busy || 'Loading homology workspace…'}</Box>

  const templateArrows = (template: TemplateSelection, compact = false) => ([-1, 1] as const).map(direction => {
    const next = moveTemplate(project.templates, template.id, direction)
    const label = `Move template ${direction === -1 ? 'up' : 'down'}`
    const title = next === 'incompatible'
      ? 'The first structure must have a template for every target chain.'
      : label
    return <Tooltip key={direction} title={title}><span>
      <IconButton aria-label={`${label}: ${template.file.split('/').pop()} · ${template.chain}`}
        sx={compact ? compactIconButtonSx : undefined} color="primary"
        disabled={busy !== '' || !Array.isArray(next)}
        onClick={() => {
          if (Array.isArray(next)) commitGroups(orderAlignmentGroups(project.alignmentGroups, next), next)
        }}>{direction === -1 ? <ArrowUpwardIcon /> : <ArrowDownwardIcon />}</IconButton>
    </span></Tooltip>
  })

  const rename = () => {
    if (!nameDraft?.trim()) return
    update({ name: nameDraft.trim() })
    setNameDraft(null)
  }
  const createNamed = () => {
    if (!newName?.trim()) return
    void createProject(newName.trim())
    setNewName(null)
  }
  return (
    <Box sx={{ height: '100%', minHeight: 0, display: 'flex', flexDirection: 'column' }}>
      <Box sx={projectToolbarSx}>
        {nameDraft === null ? <>
        <FormControl size="small" sx={wideControlSx} disabled={!saved || !!busy}>
          <InputLabel>Project</InputLabel>
          <Select label="Project" value={project.id} onChange={event => loadProject(event.target.value)}>
            {projects.map(item => <MenuItem key={item.id} value={item.id}>{item.id === project.id ? project.name : item.name}</MenuItem>)}
          </Select>
        </FormControl>
        <Tooltip title="Rename project"><IconButton aria-label="Rename project" onClick={() => setNameDraft(project.name)}><EditIcon /></IconButton></Tooltip>
        <Button startIcon={<AddIcon />} disabled={!saved || !!busy} onClick={() => setNewName('')}>New project</Button>
        </> : <>
          <TextField autoFocus sx={wideControlSx} label="Project name" value={nameDraft}
            onFocus={event => event.target.select()} onChange={event => setNameDraft(event.target.value)}
            onKeyDown={event => {
              if (event.key === 'Enter') rename()
              if (event.key === 'Escape') { event.stopPropagation(); setNameDraft(null) }
            }} />
          <IconButton title="Save name" aria-label="Save name" disabled={!nameDraft.trim()} onClick={rename}><CheckIcon /></IconButton>
          <IconButton title="Cancel rename" aria-label="Cancel rename" onClick={() => setNameDraft(null)}><CloseIcon /></IconButton>
        </>}
        <Typography variant="caption" color="text.secondary" sx={{ ml: 'auto' }}>{saved ? 'Saved' : 'Saving…'}</Typography>
      </Box>
      <Dialog open={newName !== null} onClose={() => setNewName(null)} fullWidth maxWidth="xs">
        <DialogTitle>New homology project</DialogTitle>
        <DialogContent><TextField autoFocus fullWidth sx={{ mt: 1 }} label="Project name" value={newName ?? ''}
          onChange={event => setNewName(event.target.value)} onKeyDown={event => { if (event.key === 'Enter') createNamed() }} /></DialogContent>
        <DialogActions><Button onClick={() => setNewName(null)}>Cancel</Button>
          <Button variant="contained" disabled={!newName?.trim()} onClick={createNamed}>Create</Button></DialogActions>
      </Dialog>
      <Tabs value={tab} onChange={(_event, value) => setTab(value)} variant="scrollable" scrollButtons="auto" sx={{ borderBottom: 1, borderColor: 'divider' }}>
        <Tab label="1. Target" /><Tab label="2. Templates" /><Tab label="3. Alignment" /><Tab label="4. Model" />
      </Tabs>
      <Box sx={workflowContentSx}>
        {error && <Alert severity="error" sx={{ mb: 1 }}>{error}</Alert>}
        {homologyJob.error && <Alert severity="error" sx={{ mb: 1 }}>{homologyJob.error}</Alert>}
        {homologyJob.job && <Box sx={{ mb: 1 }}>
          <Typography variant="body2">{managedJobStatusLabel(homologyJob.job)}</Typography>
          {homologyJob.active && <>
            <Typography variant="caption">{homologyProgress?.label}. Continues after closing or reloading this tab.</Typography>
            <LinearProgress sx={{ my: 1 }} variant={homologyProgress?.percent === undefined ? 'indeterminate' : 'determinate'}
              value={homologyProgress?.percent} aria-label="Homology stage progress" />
            <Button color="error" variant="outlined" onClick={() => void homologyJob.stop()}
              disabled={homologyJob.stopping || activeWorkspace?.effectiveRole === 'reader'}>
              {homologyJob.stopping ? 'Stopping…' : 'Stop Homology'}
            </Button>
          </>}
          <Box sx={{ display: 'flex', flexWrap: 'wrap', gap: 1 }}>
            {!homologyJob.active && <RunStructureInspection key={homologyJob.job.id} workspaceId={activeWorkspaceId} runDirectory={homologyJob.job.outputDir} />}
            {([['Stdout', homologyJob.job.stdoutLog], ['Stderr', homologyJob.job.stderrLog]] as const).map(([label, file]) =>
              <Button key={label} onClick={() => {
                useWorkspaceStore.getState().setTextPreview({ workspaceId: activeWorkspaceId, file, name: `Homology · ${label}` })
                window.dispatchEvent(new Event('dvbfixer:open-text-viewer'))
              }}>{label}</Button>)}
          </Box>
        </Box>}
        {modelDiffusion &&
          <DiffusionSeedOutcomes diffusion={modelDiffusion} onOpenReport={file => {
            useWorkspaceStore.getState().setTextPreview({ workspaceId: activeWorkspaceId, file, name: 'Homology · Per-seed validation' })
            window.dispatchEvent(new Event('dvbfixer:open-text-viewer'))
          }} />}
        {modelErrors.length > 0 && <Alert severity="error" sx={{ mb: 1 }}>
          <Typography variant="body2" sx={{ fontWeight: 700 }}>Errors / validation failures</Typography>
          {modelErrors.slice(0, 12).map(message => <Typography variant="body2" key={message}>{message}</Typography>)}
        </Alert>}
        {modelWarnings.length > 0 && <Alert severity="warning" sx={{ mb: 1 }}>
          {modelWarnings.map(warning => <Typography variant="body2" key={warning}>{warning}</Typography>)}
        </Alert>}
        {message && <Alert severity="success" sx={{ mb: 1 }}>{message}</Alert>}
        {busy && <Alert severity="info" icon={<CircularProgress size={16} />} sx={{ mb: 1 }}>{busy}</Alert>}

        {tab === 0 && (
          <Box sx={workflowStageSx}>
            <Typography variant="body2">Enter one FASTA record per target chain. Sequence residues are edited here; the alignment tab edits gaps only.</Typography>
            <Box sx={homologyToolbarSx}>
              <FormControl size="small" sx={targetSourceControlSx}><InputLabel>Workspace file</InputLabel>
                <Select label="Workspace file" value={targetSource} onChange={event => setTargetSource(event.target.value)}>
                  {artifacts.map(item => <MenuItem key={item.file} value={item.file}>{item.name || item.file} · {item.file}</MenuItem>)}
                </Select>
              </FormControl>
              <Tooltip title={targetSource && !targetSourceSupported ? 'This file type does not contain a supported protein sequence' : 'Parse protein sequences into Target FASTA'}>
                <Box component="span" sx={{ ...toolbarTooltipWrapperSx, ml: 'auto' }}><Button sx={primaryActionSx} variant="outlined" onClick={parseTargetSource} disabled={!targetSource || !targetSourceSupported || busy !== ''}>Parse sequence</Button></Box>
              </Tooltip>
            </Box>
            {!!parsePreview.length && <Box sx={{ border: 1, borderColor: 'divider', borderRadius: 1, p: 1 }}>
              <Typography variant="subtitle2" sx={{ mb: 0.5 }}>Parsed sequences</Typography>
              <Typography variant="caption" color="text.secondary" sx={{ display: 'block', mb: 1 }}>
                Target FASTA was populated immediately. Adjust included chains or IDs below, then apply the corrections.
              </Typography>
              <Box sx={labelledFieldRowsSx}>
              {parsePreview.map((record, index) => <Box key={index} sx={sequenceRecordRowSx}>
                <Checkbox size="small" checked={record.selected} onChange={event => setParsePreview(current => current.map((item, itemIndex) => itemIndex === index ? { ...item, selected: event.target.checked } : item))} />
                <TextField size="small" label="Target/chain ID" value={record.id} onChange={event => setParsePreview(current => current.map((item, itemIndex) => itemIndex === index ? { ...item, id: event.target.value } : item))} />
                <Typography variant="caption">{record.length} aa</Typography>
              </Box>)}
              </Box>
              <Box sx={{ display: 'flex', gap: 1, mt: 1 }}><Button variant="contained" size="small" onClick={applyParsedTarget}>Apply corrections</Button><Button size="small" onClick={() => setParsePreview([])}>Close preview</Button></Box>
            </Box>}
            <TextField multiline minRows={12} label="Target FASTA" value={project.targetFasta}
              onChange={event => update({ targetFasta: event.target.value, alignmentGroups: [] })}
              slotProps={{ htmlInput: { spellCheck: false } }}
              sx={{ '& textarea': { fontFamily: 'ui-monospace, monospace' } }} />
            <Typography variant="caption">Detected chains: {targetChains.join(', ') || 'none'}</Typography>
          </Box>
        )}

        {tab === 1 && (
          <Box sx={workflowStageSx}>
            <Box sx={homologyToolbarSx}>
              <FormControl size="small" sx={toolbarControlSx}>
                <InputLabel>Target chain</InputLabel>
                <Select label="Target chain" value={activeTargetChain} disabled={!targetChains.length}
                  onChange={event => setActiveTargetChain(event.target.value)}>
                  {targetChains.map(chain => <MenuItem key={chain} value={chain}>{chain}</MenuItem>)}
                </Select>
              </FormControl>
              <FormControl size="small" sx={toolbarControlSx}>
                <InputLabel>MSA engine</InputLabel>
                <Select label="MSA engine" value={project.engine} onChange={event => update({ engine: event.target.value as HomologyProject['engine'] })}>
                  <MenuItem value="mafft" disabled={engines.mafft?.available === false}>MAFFT{engines.mafft?.available === false ? ' (missing)' : ''}</MenuItem>
                  <MenuItem value="muscle" disabled={engines.muscle?.available === false}>MUSCLE 5{engines.muscle?.available === false ? ' (missing)' : ''}</MenuItem>
                  <MenuItem value="clustalo" disabled={engines.clustalo?.available === false}>Clustal Omega{engines.clustalo?.available === false ? ' (missing)' : ''}</MenuItem>
                </Select>
              </FormControl>
              <Box sx={actionGroupSx}>
                <Button startIcon={<AddIcon />} variant="outlined" onClick={addTemplate}>Add new</Button>
                <Button startIcon={<AccountTreeIcon />} variant="outlined" onClick={() => callProjectAction('salign')} disabled={busy !== '' || project.templates.length < 2}>Structural align</Button>
                <Button sx={primaryActionSx} variant="contained" onClick={() => callProjectAction('align')} disabled={busy !== '' || !targetChains.length || !project.templates.length}>Generate MSA</Button>
              </Box>
            </Box>
            {visibleTemplates.map(template => (
              <Box key={template.id} sx={{ display: 'flex', flexWrap: 'wrap', gap: 1, alignItems: 'center' }}>
                <FormControl size="small" sx={{ flex: '1 1 240px', minWidth: 0 }}><InputLabel>Structure</InputLabel><Select label="Structure" value={template.file} onChange={event => changeTemplateFile(template, event.target.value)}>
                  {artifacts.filter(item => item.kind === 'structure').map(item => <MenuItem key={item.file} value={item.file}>{item.name || item.file}</MenuItem>)}
                </Select></FormControl>
                <FormControl size="small" sx={{ flex: '1 1 160px', minWidth: 0 }}><InputLabel>Chain</InputLabel><Select label="Chain" value={template.chain} onChange={event => updateTemplate(template.id, { chain: event.target.value })}>
                  {(chainsByFile[template.file] || []).map(chain => <MenuItem key={chain.id} value={chain.id}>
                    {chainIdentityLabel(chain.id, chain.length, targetSequenceByChain[template.targetChain] || '', chain.sequence)}
                  </MenuItem>)}
                </Select></FormControl>
                <Box sx={actionGroupSx}>
                  {templateArrows(template)}
                  <Tooltip title="Remove template"><IconButton aria-label="Remove template" onClick={() => update({ templates: project.templates.filter(item => item.id !== template.id) })}><DeleteIcon /></IconButton></Tooltip>
                </Box>
              </Box>
            ))}
          </Box>
        )}

        {tab === 2 && (
          <Box sx={workflowStageSx}>
            <Box sx={homologyToolbarSx}>
              <input ref={alignmentImportRef} hidden type="file" accept=".fasta,.fa,.faa,.aln" onChange={event => importAlignment(event.target.files?.[0])} />
              {targetChains.length > 1 && <FormControl size="small" sx={{ minWidth: 180 }}><InputLabel>Target chain</InputLabel>
                <Select label="Target chain" value={activeTargetChain} onChange={event => setActiveTargetChain(event.target.value)}>
                  {targetChains.map(chain => <MenuItem key={chain} value={chain}>{chain}</MenuItem>)}
                </Select>
              </FormControl>}
              <Tooltip title="Undo alignment edit"><span><IconButton aria-label="Undo alignment edit" disabled={!undo.length} onClick={undoAlignment}><UndoIcon /></IconButton></span></Tooltip>
              <Tooltip title="Redo alignment edit"><span><IconButton aria-label="Redo alignment edit" disabled={!redo.length} onClick={redoAlignment}><RedoIcon /></IconButton></span></Tooltip>
              <Tooltip title={selectionSyncEnabled ? 'Alignment and 3D residue selections are linked; click to unlock' : 'Alignment and 3D residue selections are independent; click to link'}>
                <IconButton aria-label="Link alignment and 3D selections" aria-pressed={selectionSyncEnabled} onClick={() => setSelectionSyncEnabled(enabled => !enabled)} color={selectionSyncEnabled ? 'primary' : 'default'}>
                  {selectionSyncEnabled ? <LinkIcon /> : <LinkOffIcon />}
                </IconButton>
              </Tooltip>
              <Box sx={actionGroupSx}>
                <Button onClick={() => callProjectAction('align')} disabled={busy !== ''}>Reset from {project.engine}</Button>
                <Button variant="outlined" onClick={() => alignmentImportRef.current?.click()}>Import aligned FASTA</Button>
                <Button variant="outlined" onClick={exportAlignment} disabled={!project.alignmentGroups.length}>Export alignment</Button>
              </Box>
            </Box>
            {!project.alignmentGroups.length && <Alert severity="info">Generate an alignment from the Templates tab.</Alert>}
            {project.alignmentGroups.map((group, groupIndex) => {
              if (group.chainId !== activeTargetChain) return null
              const lengths = new Set(group.rows.map(row => row.sequence.length))
              const consensus = consensusFor(group.rows)
              const reference = group.rows.find(row => row.kind === 'target')?.sequence || ''
              const owners = new Map<number, string>()
              return (
                <Box key={group.chainId} sx={{ border: 1, borderColor: lengths.size === 1 ? 'divider' : 'error.main', borderRadius: 1 }}>
                  <Box sx={projectToolbarSx}>
                    <Typography variant="subtitle2">Target chain {group.chainId} · {group.rows[0]?.sequence.length || 0} columns</Typography>
                    <Button size="small" onClick={() => addGapColumn(groupIndex, activeColumn)}>Add gap column</Button>
                    <Button size="small" onClick={() => removeGapColumn(groupIndex, activeColumn)}
                      disabled={!group.rows.every(row => row.sequence[activeColumn] === '-')}>Remove all-gap column</Button>
                  </Box>
                  {lengths.size !== 1 && <Alert severity="warning" sx={{ mb: 1 }}>Rows must have equal lengths before modeling.</Alert>}
                  <Typography variant="caption" color="text.secondary" sx={{ px: 1 }}>
                    Drag to select template residues · Blue: selected · Stripes: earlier template takes priority · Lavender: 3D only
                  </Typography>
                  <Box sx={{ overflowX: 'auto', overflowY: 'hidden', fontFamily: 'ui-monospace, "Cascadia Mono", monospace', userSelect: 'none' }}>
                    <Box sx={{ minWidth: 'max-content', py: 1 }}>
                      <AlignmentCells label="consensus" sequence={consensus} annotation />
                      {group.rows.map(row => {
                        const masks = group.masks[row.id] || []
                        const template = row.kind === 'template'
                          ? project.templates.find(item => item.id === row.templateId)
                          : undefined
                        const sourceName = template?.file.split('/').pop() || template?.label || row.id
                        const rowLabel = row.kind === 'target' ? `Target: ${row.id}` : `${sourceName} · ${template?.chain ?? ''}`
                        const selected = row.kind === 'target' ? new Set<number>() : preview?.row === row
                          ? preview.columns : maskColumns(row.sequence, masks, group.maskModes?.[row.id])
                        const comparisonLine = comparisonToReference(reference, row.sequence)
                        const inspecting = new Set(selectionSyncEnabled && template && template.file === primaryFile
                          ? alignmentColumnsForResidues(row.sequence, new Set([...selected3dResidues.values()]
                            .filter(item => item.chainId === template.chain).map(item => item.seqId))) : [])
                        const overlaps = new Map<number, string>()
                        let used = 0
                        for (const column of selected) {
                          const owner = owners.get(column)
                          if (owner) overlaps.set(column, owner)
                          else if (reference[column] && reference[column] !== '-') { owners.set(column, rowLabel); used++ }
                        }
                        return <Box key={row.id} sx={{ mb: 1.5 }}>
                          {row.kind === 'template' && <AlignmentCells label={<Box sx={alignmentRowActionsSx}>
                            <Button sx={inlineActionSx} onClick={() => selectTemplateColumns(groupIndex, row, 0, [...maskColumns(row.sequence)], 'all')}>All</Button>
                            <Button sx={inlineActionSx} onClick={() => selectTemplateColumns(groupIndex, row, 0, [], 'none')}>Clear</Button>
                            <Typography variant="caption">{selected.size} selected · {used} used</Typography>
                          </Box>} sequence={comparisonLine} annotation />}
                          <Box sx={{ display: 'flex', alignItems: 'center', minWidth: 'max-content' }}>
                            <Box sx={{ position: 'sticky', left: 0, zIndex: 2, bgcolor: 'background.paper', width: ALIGNMENT_LABEL_WIDTH, flexShrink: 0, px: 1, display: 'flex', alignItems: 'center', gap: 0.25, overflow: 'hidden' }}>
                              <Typography noWrap title={rowLabel} variant="caption" sx={{ flex: 1, fontWeight: 600 }}>{rowLabel}</Typography>
                              {template && templateArrows(template, true)}
                              <Tooltip title="Move selected gap left"><span><Button aria-label="Move selected gap left" size="small" sx={compactIconButtonSx} onClick={() => moveGap(groupIndex, row, -1)}>←</Button></span></Tooltip>
                              <Tooltip title="Move selected gap right"><span><Button aria-label="Move selected gap right" size="small" sx={compactIconButtonSx} onClick={() => moveGap(groupIndex, row, 1)}>→</Button></span></Tooltip>
                            </Box>
                            {Array.from(row.sequence).map((character, column) => {
                              const modelSelected = selected.has(column)
                              const comparison = row.kind === 'template' ? comparisonLine[column] : '*'
                              const targetMatch = row.kind === 'template' && comparison === '*'
                              const color = character === '-' ? '#9e9e9e' : RESIDUE_CLASS_COLORS[residueClass(character)]
                              const detail = overlaps.has(column) ? ` · Priority: ${overlaps.get(column)}` : modelSelected && reference[column] === '-' ? ' · Target gap' : ''
                              return <Tooltip key={column} title={`${rowLabel} · column ${column + 1}${detail}`}>
                                <Box component="button" aria-pressed={row.kind === 'template' && character !== '-' ? modelSelected : undefined}
                                  onClick={event => { if (event.detail === 0) beginSelection(groupIndex, row, selected, column, event) }}
                                  onMouseDown={event => {
                                  event.preventDefault()
                                  beginSelection(groupIndex, row, selected, column, event)
                                }} onMouseEnter={event => {
                                  const drag = alignmentDragRef.current
                                  if (drag?.row === row && (event.buttons & 1)) drag.move(column)
                                }} sx={{
                                  ...alignmentCellSx,
                                  borderBottom: comparison === '×' ? '2px solid #ef5350' : anchors[row.id] === column ? '2px solid #4a76c4' : '2px solid transparent',
                                  bgcolor: character === '-' ? 'grey.100' : '#fff',
                                  color,
                                  ...alignmentSelectionSx(modelSelected, inspecting.has(column), overlaps.has(column)),
                                  fontWeight: targetMatch ? 800 : comparison === '×' ? 600 : 500,
                                  cursor: character === '-' ? 'default' : 'pointer',
                                }}>{character}</Box>
                              </Tooltip>
                            })}
                          </Box>
                        </Box>
                      })}
                    </Box>
                  </Box>
                </Box>
              )
            })}
          </Box>
        )}

        {tab === 3 && (
          <Box sx={workflowStageSx}>
            <Box sx={{ ...homologyToolbarSx, ...formActionRowSx }}>
              <FormControl size="small" sx={toolbarControlSx}><InputLabel>Backend</InputLabel><Select label="Backend" value={project.modelOptions['--backend'] ?? 'modeller'}
                onChange={event => setModelBackend(String(event.target.value))}>
                <MenuItem value="modeller">Modeller</MenuItem>{!cpu && <MenuItem value="diffusion">Diffusion</MenuItem>}
              </Select></FormControl>
              {(project.modelOptions['--backend'] ?? 'modeller') === 'modeller' ? <>
                <TextField sx={toolbarControlSx} size="small" type="number" label="Models" value={project.modelOptions['--num-models'] ?? 5}
                  onChange={event => update({ modelOptions: { ...project.modelOptions, '--num-models': Number(event.target.value) } })} />
                <FormControl size="small" sx={toolbarControlSx}><InputLabel id="homology-loop-label">Loop refinement</InputLabel>
                  <Select labelId="homology-loop-label" label="Loop refinement"
                    value={project.modelOptions['--no-loop-refine'] ? 'off' : 'on'}
                    onChange={event => update({ modelOptions: { ...project.modelOptions, '--no-loop-refine': event.target.value === 'off' } })}>
                    <MenuItem value="on">On (LoopModel)</MenuItem>
                    <MenuItem value="off">Off (AutoModel)</MenuItem>
                  </Select>
                </FormControl>
                <TextField sx={toolbarControlSx} size="small" type="number" label="Loops per model"
                  disabled={!!project.modelOptions['--no-loop-refine']}
                  value={project.modelOptions['--num-loops'] ?? ''}
                  placeholder={`Auto: ${project.modelOptions['--num-models'] ?? 5}`}
                  slotProps={{ inputLabel: { shrink: true }, htmlInput: { min: 1, max: 1000 } }}
                  onChange={event => update({ modelOptions: { ...project.modelOptions,
                    '--num-loops': event.target.value === '' ? '' : Number(event.target.value) } })} />
                <FormControl size="small" sx={toolbarControlSx} disabled={!!project.modelOptions['--no-loop-refine']}><InputLabel>MD refinement</InputLabel><Select label="MD refinement" value={project.modelOptions['--md-level'] ?? 'fast'}
                  onChange={event => update({ modelOptions: { ...project.modelOptions, '--md-level': event.target.value } })}>
                  {['none', 'fast', 'slow', 'very_slow', 'slow_large'].map(level => <MenuItem key={level} value={level}>{level}</MenuItem>)}
                </Select></FormControl>
              </> : <>
                <FormControl size="small" sx={toolbarControlSx}><InputLabel>Diffusion model</InputLabel>
                  <Select label="Diffusion model" value={project.modelOptions['--diffusion-model'] ?? ''}
                     onChange={event => {
                       const options: Record<string, string | number | boolean> = { ...project.modelOptions, '--diffusion-model': event.target.value }
                       delete options['--diffusion-context']
                       update({ modelOptions: options })
                     }}>
                    <MenuItem value="">Auto</MenuItem><MenuItem value="protenix">Protenix</MenuItem><MenuItem value="protpardelle">Protpardelle</MenuItem>
                  </Select>
                </FormControl>
                <TextField sx={toolbarControlSx} size="small" label="Seeds" value={project.modelOptions['--diffusion-seed'] ?? ''}
                  placeholder="7" error={!!diffusionSeedError(project.modelOptions['--diffusion-seed'])}
                   helperText={diffusionSeedError(project.modelOptions['--diffusion-seed']) || '1, 17, 148 · default: 7'}
                  onChange={event => update({ modelOptions: { ...project.modelOptions, '--diffusion-seed': event.target.value } })} />
                <FormControl size="small" sx={toolbarControlSx}><InputLabel>Anchor repair</InputLabel>
                  <Select label="Anchor repair" value={project.modelOptions['--no-relax-anchors'] ? 'disabled' : 'enabled'}
                    onChange={event => update({ modelOptions: { ...project.modelOptions, '--no-relax-anchors': event.target.value === 'disabled' } })}>
                    <MenuItem value="enabled">Geometry-gated</MenuItem><MenuItem value="disabled">Keep anchors fixed</MenuItem>
                  </Select>
                </FormControl>
                <FormControl size="small" sx={toolbarControlSx}><InputLabel>Anchor restraints</InputLabel>
                  <Select label="Anchor restraints" value={project.modelOptions['--no-anchor-bfactor-weighting'] ? 'uniform' : 'auto'}
                    onChange={event => update({ modelOptions: { ...project.modelOptions, '--no-anchor-bfactor-weighting': event.target.value === 'uniform' } })}>
                    <MenuItem value="auto">Auto</MenuItem><MenuItem value="uniform">Uniform</MenuItem>
                  </Select>
                </FormControl>
                 {project.modelOptions['--diffusion-model'] === 'protenix' && <FormControl size="small" sx={toolbarControlSx}><InputLabel>Protein context</InputLabel>
                   <Select label="Protein context" value={project.modelOptions['--diffusion-context'] === 'none' ? 'auto' : project.modelOptions['--diffusion-context'] ?? 'auto'}
                    onChange={event => update({ modelOptions: { ...project.modelOptions, '--diffusion-context': event.target.value } })}>
                     <MenuItem value="auto">Full if within limit, otherwise motif</MenuItem><MenuItem value="local">Motif</MenuItem><MenuItem value="full">Full structure</MenuItem>
                  </Select>
                 </FormControl>}
                 <FormControl size="small" sx={toolbarControlSx}><InputLabel>Covered edits</InputLabel>
                  <Select label="Covered edits" value={project.modelOptions['--diffusion-regenerate-covered'] ? 'regenerate' : 'reject'}
                    onChange={event => {
                      const options: Record<string, string | number | boolean> = { ...project.modelOptions, '--diffusion-regenerate-covered': event.target.value === 'regenerate' }
                      if (event.target.value !== 'regenerate') delete options['--diffusion-edit-flanks']
                      update({ modelOptions: options })
                    }}>
                    <MenuItem value="reject">Reject</MenuItem><MenuItem value="regenerate">Regenerate (experimental)</MenuItem>
                  </Select>
                </FormControl>
                {project.modelOptions['--diffusion-regenerate-covered'] === true && <FormControl size="small" sx={toolbarControlSx}><InputLabel>Edit flanks</InputLabel>
                  <Select label="Edit flanks" value={project.modelOptions['--diffusion-edit-flanks'] ?? 1}
                    onChange={event => update({ modelOptions: { ...project.modelOptions, '--diffusion-edit-flanks': Number(event.target.value) } })}>
                    {[1, 2, 3, 4, 5].map(value => <MenuItem key={value} value={value}>{value} per side</MenuItem>)}
                  </Select>
                </FormControl>}
              </>}
              <Button sx={{ ...primaryActionSx, ml: 'auto' }} variant="contained"
                 onClick={runModel} disabled={cpu?.modeller === false || busy !== '' || homologyJob.active || homologyJob.submitting || activeWorkspace?.effectiveRole === 'reader' || !project.alignmentGroups.length}>
                 {cpu?.modeller === false ? 'License required' : (project.modelOptions['--backend'] ?? 'modeller') === 'diffusion' ? 'Run Diffusion' : 'Run Modeller'}</Button>
            </Box>
            <Typography variant="caption" color="text.secondary">
              Templates form one fitted model. Earlier templates take priority in overlaps.
            </Typography>
            {project.modelOptions['--backend'] === 'diffusion' && <>
              <Typography variant="caption" color="text.secondary">
                Diffusion generates eligible regions only. No fallback to Modeller.
              </Typography>
              <Box component="details" sx={{ fontSize: '0.75rem', '& summary': { cursor: 'pointer' }, '& li': { mb: 0.5 } }}>
                <summary>Modeling details</summary>
                <Box component="ul" sx={{ my: 0.5, pl: 2.5 }}>
                  <li><strong>Seeds:</strong> separate with commas or spaces. The timeout covers all candidates, not each seed.</li>
                  <li><strong>Geometry:</strong> clean models skip minimization. Repair first moves generated atoms only.</li>
                  <li><strong>Anchor repair:</strong> if enabled and needed, immediate anchors may move within backbone RMSD / Cα limits of 0.5 Å and a per-heavy-atom limit of 1.25 Å. Movements are recorded in the log and validation report.</li>
                  <li><strong>Restraints:</strong> experimental B factors weight restraints only; unknown provenance uses uniform weights.</li>
                  <li><strong>Protpardelle CUDA/MPS:</strong> source-only local context; case-tested for one CYS-free internal gap of 5–10 residues and at most 512 source residues. Full/none context is unsupported. Apple refinement uses CPU.</li>
                </Box>
              </Box>
            </>}
          </Box>
        )}
      </Box>
    </Box>
  )
}
