import { useState, useEffect, useLayoutEffect, useCallback, useMemo, useRef } from 'react'
import Box from '@mui/material/Box'
import Typography from '@mui/material/Typography'
import Tabs from '@mui/material/Tabs'
import Tab from '@mui/material/Tab'
import Button from '@mui/material/Button'
import Checkbox from '@mui/material/Checkbox'
import TextField from '@mui/material/TextField'
import FormControl from '@mui/material/FormControl'
import FormControlLabel from '@mui/material/FormControlLabel'
import InputLabel from '@mui/material/InputLabel'
import Select from '@mui/material/Select'
import MenuItem from '@mui/material/MenuItem'
import CircularProgress from '@mui/material/CircularProgress'
import Alert from '@mui/material/Alert'
import Chip from '@mui/material/Chip'
import Divider from '@mui/material/Divider'
import PlayArrowIcon from '@mui/icons-material/PlayArrow'
import RefreshIcon from '@mui/icons-material/Refresh'
import CancelIcon from '@mui/icons-material/CancelOutlined'
import IconButton from '@mui/material/IconButton'
import Tooltip from '@mui/material/Tooltip'
import { useStructureStore } from '../stores/structureStore'
import { alignSequences, chainToSequence } from '../lib/alignment'
import { filterSequenceableChains } from '../lib/chain-grouping'
import { useWorkspaceStore, workspaceFileUrl, type WorkspaceArtifact } from '../stores/workspaceStore'
import { acceptManagedJobUpdate, createManagedJobRequest, isActiveManagedJob, managedJobStatusLabel, mergeManagedJobHistory, outputMatchesManagedJob, selectRestoredManagedJob, selectToolManagedJob, toolRunBlocked, type ManagedJobRecord } from '../lib/managed-jobs'
import { structureMetaFromArtifact } from '../lib/workspace-metadata'
import { apiFetch, apiSse } from '../lib/api-client'
import { v1Client } from '../lib/v1-client'
import { formValues, workflowOptionActive, workflowValues } from '../lib/workflow-backend-options'
import { ToolOutput } from './ToolOutput'
import { AltlocPanel } from './AltlocPanel'
import { useCapabilities } from '../hooks/useRestricted'
import { inputFormat } from '../lib/profile'
import { ToolGroupMenu } from './ToolGroupMenu'
import { loadToolReports, type ToolReportPreview } from '../lib/tool-output'
import { orderToolTabs } from '../lib/tool-tab-order'
import { resolveToolCategory } from '../lib/tool-navigation'
import { diffusionSeedError } from '../lib/diffusion-seeds'
import { retryAfterMs } from '../lib/job-monitor-polling'
import { namingOutputMatches, runNamingConversion } from '../lib/naming-conversion'
import { syncSequenceEditorLayout } from '../lib/sequence-editor-layout'
import { commandActionGroupSx, commandInputSx, formActionRowSx, panelToolbarSx, primaryActionSx } from '../ui/layout'

// Re-declare the spec types here (mirrors server/dvbfixer-spec.ts) so the
// frontend doesn't have to import server/. The actual spec is fetched at
// runtime from /api/dvbfixer-spec.
interface FlagDef {
  flag: string
  dest: string
  label: string
  type: 'bool' | 'number' | 'text' | 'select' | 'artifact'
  group: string
  default?: string | number | boolean | Array<string | number>
  options?: Array<string | number>
  min?: number
  max?: number
  step?: number
  help?: string
  required?: boolean
  repeatable?: boolean
  multi?: boolean
  falseFlag?: string
  exclusiveGroup?: string
  name?: string
  nargs?: string | number | null
}
interface CommandDef {
  name: string
  label: string
  description: string
  category: string
  inputs: FlagDef[]
  flags: FlagDef[]
  groups: Array<{ name: string; fields: string[] }>
  unavailable?: [string, string[]][]
  outputExtension: string
  outputMode: 'file' | 'prefix' | 'directory' | 'stdout'
  hasOutput: boolean
  batch: boolean
  successCodes: number[]
  specialized?: boolean
}

interface StructureEntry {
  id: string
  file: string
  name: string
  kind?: string
  artifactType?: string
}

interface RunResult {
  jobId: string
  workspaceId: string
  ok: boolean
  command: string
  outputFile: string
  outputDir: string
  /** When the run failed, the output folder is moved here (relative to structures/). */
  movedTo?: string | null
  stdout: string
  stderr: string
  exitCode: number
  reports?: ToolReportPreview[]
}

/**
 * Multiline text input with an inline overlay that colors SEQRES-only
 * residues greyed + italic — matches the Sequence panel's missing-residue
 * style. Used by the DVBFixer model tab's per-chain FASTA boxes.
 *
 * Underlay is a non-interactive `<div>` rendered absolutely under a
 * transparent-text `<textarea>` (caret stays visible via caretColor).
 * Both layers share identical font/padding/wrap rules — alignment is
 * pixel-perfect by construction.
 *
 * Edited sequences are aligned back to the parsed coverage map. The mirror
 * follows the native editor's client viewport and scroll position after edits,
 * alignment updates and resizing; it never owns selection or cursor navigation.
 */
interface HighlightedFastaInputProps {
  value: string
  onChange: (v: string) => void
  label: string
  placeholder?: string
  parsedSequence?: string
  presentMap?: boolean[]
  minRows?: number
}
function HighlightedFastaInput({
  value, onChange, label, placeholder,
  parsedSequence, presentMap, minRows = 3,
}: HighlightedFastaInputProps) {
  const editorRef = useRef<HTMLTextAreaElement>(null)
  const underlayRef = useRef<HTMLDivElement>(null)
  const biologicalValue = value.replace(/\s+/g, '')
  const [coverageMap, setCoverageMap] = useState<boolean[] | undefined>(presentMap)
  useEffect(() => {
    if (parsedSequence === undefined || presentMap === undefined) {
      setCoverageMap(undefined)
      return
    }
    if (biologicalValue.length === parsedSequence.length) {
      setCoverageMap(presentMap)
      return
    }
    // Affine alignment is O(m*n). Debounce ordinary edits and decline very
    // large matrices instead of freezing the form.
    if (biologicalValue.length * parsedSequence.length > 250_000) {
      setCoverageMap(undefined)
      return
    }
    const timer = window.setTimeout(() => {
      const aligned = alignSequences(biologicalValue.toUpperCase(), parsedSequence.toUpperCase())
      const mapped: boolean[] = []
      let parsedIndex = 0
      for (let column = 0; column < aligned.length; column++) {
        const edited = aligned.alignedA[column]
        const parsed = aligned.alignedB[column]
        if (edited !== '-') {
          mapped.push(parsed === '-' ? false : presentMap[parsedIndex] !== false)
        }
        if (parsed !== '-') parsedIndex++
      }
      setCoverageMap(mapped)
    }, 180)
    return () => window.clearTimeout(timer)
  }, [biologicalValue, parsedSequence, presentMap])
  const isHighlighted = coverageMap !== undefined
  const onScroll = useCallback(() => {
    if (underlayRef.current && editorRef.current) {
      syncSequenceEditorLayout(editorRef.current, underlayRef.current)
    }
  }, [])
  // Deleting a prefix can clamp the native scroll position without a user scroll
  // event. A scrollbar can also change the wrapping width. Resync after React
  // updates either text or highlighting, before the mismatched mirror is painted.
  useLayoutEffect(onScroll, [onScroll, value, coverageMap])
  useLayoutEffect(() => {
    const editor = editorRef.current
    if (!editor || typeof ResizeObserver === 'undefined') return
    const observer = new ResizeObserver(onScroll)
    observer.observe(editor)
    return () => observer.disconnect()
  }, [onScroll])
  const FONT = 'ui-monospace, monospace'
  const FONT_SIZE = '0.7rem'
  const LINE_HEIGHT = 1.5
  const PADDING = '6px 8px'
  // Approximate height = lineHeight * fontSize * rows + vertical padding.
  // 0.7rem ≈ 11.2px → row ≈ 16.8px; minRows=3 → ~50px content + 12px pad.
  const contentHeight = `calc(${LINE_HEIGHT}em * ${minRows})`
  return (
    <Box sx={{
      position: 'relative',
      border: 1, borderColor: 'divider', borderRadius: 1,
      pt: 1.25, px: 1, pb: 0.5,
      transition: 'border-color 120ms',
      '&:focus-within': { borderColor: 'primary.main' },
    }}>
      <Typography
        variant="caption"
        sx={{
          position: 'absolute', top: -7, left: 8,
          px: 0.5, bgcolor: 'background.paper',
          fontSize: '0.65rem', color: 'text.secondary',
          pointerEvents: 'none',
        }}
      >
        {label}
      </Typography>
      <Box sx={{ position: 'relative', height: contentHeight }}>
        <Box
          ref={underlayRef}
          aria-hidden
          sx={{
            position: 'absolute', inset: 0,
            pointerEvents: 'none', overflow: 'hidden',
            fontFamily: FONT, fontSize: FONT_SIZE, lineHeight: LINE_HEIGHT,
            fontVariantLigatures: 'none',
            whiteSpace: 'pre-wrap', wordBreak: 'break-all',
            padding: PADDING,
            color: 'text.primary',
            boxSizing: 'border-box',
          }}
        >
          {isHighlighted
            ? (() => {
                let biologicalIndex = 0
                return Array.from(value).map((ch, i) => {
                  const index = /\s/.test(ch) ? -1 : biologicalIndex++
                  return (
                <span
                  key={i}
                  style={index >= 0 && coverageMap[index] === false
                    ? { color: '#b5bfcc', fontStyle: 'italic', fontWeight: 400 }
                    : undefined}
                >{ch}</span>
                  )
                })
              })()
            : value || (
                <span style={{ color: '#9ea7b3', fontStyle: 'italic' }}>
                  {placeholder ?? ''}
                </span>
              )}
          {/* Keep the last empty line scrollable, just like the native textarea. */}
          {'\u200b'}
        </Box>
        <textarea
          ref={editorRef}
          aria-label={label}
          value={value}
          onChange={(e) => onChange(e.target.value)}
          onScroll={onScroll}
          spellCheck={false}
          style={{
            position: 'absolute', inset: 0,
            width: '100%', height: '100%',
            border: 'none', outline: 'none', resize: 'none',
            background: 'transparent', color: 'transparent',
            caretColor: '#1976d2',
            fontFamily: FONT, fontSize: FONT_SIZE, lineHeight: LINE_HEIGHT,
            fontVariantLigatures: 'none',
            padding: PADDING,
            whiteSpace: 'pre-wrap', wordBreak: 'break-all',
            boxSizing: 'border-box',
            margin: 0,
          }}
        />
      </Box>
    </Box>
  )
}

export function DVBFixerPanel() {
  const restricted = !useCapabilities().attachments
  const [commands, setCommands] = useState<CommandDef[]>([])
  const [tabIdx, setTabIdx] = useState(0)
  const [category, setCategory] = useState('')
  const [structures, setStructures] = useState<StructureEntry[]>([])
  const [inputFile, setInputFile] = useState<string>('')
  const [inputsByCommand, setInputsByCommand] = useState<Record<string, Record<string, string | string[]>>>({})
  const [values, setValues] = useState<Record<string, Record<string, any>>>({})
  const [job, setJob] = useState<ManagedJobRecord | null>(null)
  const [jobHistory, setJobHistory] = useState<ManagedJobRecord[]>([])
  const [submitting, setSubmitting] = useState(false)
  const [cancelling, setCancelling] = useState(false)
  const [result, setResult] = useState<RunResult | null>(null)
  const [namingResult, setNamingResult] = useState<RunResult | null>(null)
  const [error, setError] = useState<string | null>(null)
  const workspace = useWorkspaceStore(state => state.active)
  const workspaceRevision = useWorkspaceStore(state => state.revision)
  const reloadWorkspace = useWorkspaceStore(state => state.reload)
  const updateToolState = useWorkspaceStore(state => state.updateToolState)
  const terminalHandledRef = useRef<Set<string>>(new Set())
  const submittedViewRef = useRef(new Map<string, { file: string | null; input: string }>())
  const submitInFlightRef = useRef(false)
  const workspaceEpochRef = useRef(0)
  const pendingToolRef = useRef<string | null>(null)

  const categories = useMemo(() => Array.from(new Set(commands.map(command => command.category))), [commands])
  const visibleCommands = useMemo(() => orderToolTabs(commands.filter(command => command.category === category)), [commands, category])
  const activeCmd = visibleCommands[tabIdx]
  const activeValues = useMemo(() => activeCmd ? values[activeCmd.name] ?? {} : {}, [activeCmd, values])
  const knownJobs = useMemo(() => mergeManagedJobHistory(jobHistory, job), [jobHistory, job])
  const toolJob = selectToolManagedJob(knownJobs, workspace?.id, activeCmd?.name)
  // Gate during render, not just in an effect: switching tabs must never flash
  // a previous tool's report while the new selection's logs are being fetched.
  const namingToolResult = namingOutputMatches(namingResult, workspace?.id, activeCmd?.name) ? namingResult : null
  const toolResult = namingToolResult || (outputMatchesManagedJob(result, toolJob, workspace?.id) ? result : null)

  const jobActive = job?.workspaceId === workspace?.id && isActiveManagedJob(job)
  const toolJobActive = isActiveManagedJob(toolJob)
  const runBlocked = workspace?.effectiveRole === 'reader' || toolRunBlocked(knownJobs, workspace?.id, activeCmd?.name)
  const hasActiveJobs = knownJobs.some(isActiveManagedJob)
  const activeJobId = jobActive ? job?.id : undefined

  // Other tools keep running when a new job becomes the streamed foreground job.
  useEffect(() => {
    if (!workspace?.id || !hasActiveJobs) return
    const controller = new AbortController()
    let pending = false
    const refresh = async () => {
      if (pending) return
      pending = true
      try {
        const { data } = await v1Client.GET('/api/v1/workspaces/{workspaceId}/jobs', {
          params: { path: { workspaceId: workspace.id } }, signal: controller.signal, cache: 'no-store',
        })
        if (!data || controller.signal.aborted) return
        const jobs = data as ManagedJobRecord[]
        setJobHistory(jobs)
        setJob(current => {
          const next = jobs.find(item => item.id === current?.id)
          return next && acceptManagedJobUpdate(current, next) ? next : current
        })
      } finally { pending = false }
    }
    const timer = window.setInterval(() => { void refresh().catch(() => {}) }, 2000)
    return () => { controller.abort(); window.clearInterval(timer) }
  }, [workspace?.id, hasActiveJobs])

  // Restore an interrupted/active run whenever this panel mounts or the
  // active workspace changes. The server is the source of truth.
  useEffect(() => {
    const workspaceId = workspace?.id
    workspaceEpochRef.current++
    setJob(null)
    setJobHistory([])
    setResult(null)
    setNamingResult(null)
    setError(null)
    setCancelling(false)
    if (!workspaceId) return
    const controller = new AbortController()
    v1Client.GET('/api/v1/workspaces/{workspaceId}/jobs', {
      params: { path: { workspaceId } }, signal: controller.signal, cache: 'no-store',
    })
      .then(({ data, error, response }) => {
        if (error) throw new Error(error.error.message || `Jobs: HTTP ${response.status}`)
        if (!data) throw new Error('Jobs response is not an array')
        if (controller.signal.aborted) return
        setJobHistory(data as ManagedJobRecord[])
        const restored = selectRestoredManagedJob(data as ManagedJobRecord[])
        if (!restored || controller.signal.aborted) return
        // Historical terminal jobs are shown but must not auto-load again.
        if (!isActiveManagedJob(restored)) terminalHandledRef.current.add(restored.id)
        setJob(restored)
      })
      .catch(reason => { if (reason.name !== 'AbortError') setError(reason.message || String(reason)) })
    return () => controller.abort()
  }, [workspace?.id])

  useEffect(() => {
    if (job && job.workspaceId === workspace?.id) setJobHistory(history => mergeManagedJobHistory(history, job))
  }, [job, workspace?.id])

  // Background jobs still publish artifacts, even after another tool takes focus.
  useEffect(() => {
    const completed = knownJobs.filter(item => !isActiveManagedJob(item) && submittedViewRef.current.has(item.id) &&
      item.id !== job?.id && !terminalHandledRef.current.has(item.id))
    if (!completed.length) return
    for (const item of completed) terminalHandledRef.current.add(item.id)
    void reloadWorkspace().catch(reason => setError(String(reason)))
  }, [knownJobs, job?.id, reloadWorkspace])

  // Stream state changes, with polling as a fallback for proxies where the
  // authenticated event stream is unavailable or disconnected.
  useEffect(() => {
    if (!activeJobId || !workspace?.id) return
    const workspaceId = workspace.id
    const jobId = activeJobId
    let disposed = false
    let streaming = false
    let timer: ReturnType<typeof setTimeout>
    const streamController = new AbortController()
    const apply = (next: ManagedJobRecord) => {
      if (!disposed && next.id === jobId && next.workspaceId === workspaceId) {
        setJob(current => current?.id === jobId && acceptManagedJobUpdate(current, next) ? next : current)
      }
    }
    void (async () => {
      try {
        for await (const event of apiSse(
          `/api/v1/workspaces/${encodeURIComponent(workspaceId)}/jobs/${encodeURIComponent(jobId)}/events`,
          { cache: 'no-store', signal: streamController.signal },
        )) {
          try { apply(JSON.parse(event.data) as ManagedJobRecord); streaming = true } catch { /* polling remains available */ }
        }
      } catch { /* polling remains available */ }
      finally { streaming = false }
    })()
    const poll = async () => {
      let delay = 3000
      try {
        if (!streaming && !document.hidden) {
          const { data, response } = await v1Client.GET('/api/v1/workspaces/{workspaceId}/jobs/{jobId}', {
            params: { path: { workspaceId, jobId } }, cache: 'no-store', signal: streamController.signal,
          })
          if (response.status === 429) delay = retryAfterMs(response)
          if (data) apply(data as ManagedJobRecord)
        }
      } catch { /* the next poll or SSE event can recover */ }
      if (!disposed) timer = setTimeout(poll, delay)
    }
    timer = setTimeout(poll, 3000)
    return () => { disposed = true; streamController.abort(); clearTimeout(timer) }
  }, [activeJobId, workspace?.id])

  // Fetch terminal logs for the existing output pane.
  useEffect(() => {
    if (!toolJob || isActiveManagedJob(toolJob) || workspace?.id !== toolJob.workspaceId) return
    const controller = new AbortController()
    const fetchFile = (file: string) => apiFetch(workspaceFileUrl(toolJob.workspaceId, file), { cache: 'no-store', signal: controller.signal })
    Promise.all([
      Promise.all([toolJob.stdoutLog, toolJob.stderrLog].map(async file => {
        const response = await fetchFile(file)
        if (!response.ok) throw new Error(`Cannot read run log: HTTP ${response.status}`)
        return response.text()
      })),
      loadToolReports(toolJob, fetchFile),
    ]).then(([[stdout, stderr], reports]) => {
      if (controller.signal.aborted) return
      setResult({
        jobId: toolJob.id, workspaceId: toolJob.workspaceId,
        ok: toolJob.status === 'succeeded', command: [toolJob.command, ...toolJob.args].join(' '),
        outputFile: toolJob.outputFile || '', outputDir: toolJob.outputDir,
        stdout, stderr: stderr || toolJob.error || '', exitCode: toolJob.exitCode ?? -1,
        reports,
      })
    }).catch(reason => { if (reason.name !== 'AbortError') setError(reason.message || String(reason)) })
    return () => controller.abort()
  }, [toolJob, workspace?.id])

  const loadOutputStructure = useCallback(async (workspaceId: string, outputFile: string, artifact?: WorkspaceArtifact, stillSelected: () => boolean = () => true) => {
    if (useWorkspaceStore.getState().active?.id !== workspaceId) return
    const plugin = useStructureStore.getState().plugin
    if (!plugin) return
    const response = await apiFetch(workspaceFileUrl(workspaceId, outputFile), { cache: 'no-store' })
    if (!response.ok) throw new Error(`Output cannot be loaded: HTTP ${response.status}`)
    const text = await response.text()
    if (useWorkspaceStore.getState().active?.id !== workspaceId || !stillSelected()) return
    const format = /\.(cif|mmcif)$/i.test(outputFile) ? 'mmcif' : 'pdb'
    await plugin.clear()
    const data = await plugin.builders.data.rawData({ data: text, label: outputFile })
    const trajectory = await plugin.builders.structure.parseTrajectory(data, format as any)
    await plugin.builders.structure.hierarchy.applyPreset(trajectory, 'default', {
      structure: { name: 'model', params: {} },
    })
    if (useWorkspaceStore.getState().active?.id !== workspaceId) return
    if (artifact) useStructureStore.getState().setMeta(structureMetaFromArtifact(artifact))
    useStructureStore.getState().setFileName(outputFile)
    userPickedInputRef.current = false
    setInputFile(outputFile)
  }, [])

  // A newly-completed successful job registers artifacts server-side. Refresh
  // once and load its primary structure, without replaying historical jobs.
  useEffect(() => {
    if (!job || isActiveManagedJob(job) || terminalHandledRef.current.has(job.id) || workspace?.id !== job.workspaceId) return
    terminalHandledRef.current.add(job.id)
    setCancelling(false)
    const workspaceId = workspace.id
    let disposed = false
    ;(async () => {
      const refreshed = await reloadWorkspace()
      if (disposed || job.status !== 'succeeded' || !job.outputFile || !/\.(pdb|cif|mmcif|gro)$/i.test(job.outputFile)) return
      const started = submittedViewRef.current.get(job.id)
      if (!started || job.command !== activeCmd?.name || inputFile !== started.input ||
        useStructureStore.getState().fileName !== started.file) return
      const artifact = refreshed?.artifacts.find(item => item.file === job.outputFile)
      await loadOutputStructure(workspaceId, job.outputFile, artifact,
        () => !disposed && useStructureStore.getState().fileName === started.file)
    })().catch(reason => setError(reason.message || String(reason)))
    return () => { disposed = true }
  }, [job, reloadWorkspace, workspace?.id, loadOutputStructure, activeCmd?.name, inputFile])

  const fetchSpec = useCallback(() => {
    apiFetch(`/api/dvbfixer-spec?t=${Date.now()}`, { cache: 'no-store' })
      .then(r => r.ok ? r.json() : Promise.reject(`spec ${r.status}`))
      .then((data: CommandDef[]) => {
        setCommands(data)
        setCategory(current => current || data[0]?.category || '')
        setValues(prev => formValues(data, prev))
      })
      .catch(() => {})
  }, [])

  useEffect(() => { fetchSpec() }, [fetchSpec])

  useEffect(() => {
    setStructures((workspace?.artifacts || []).filter(item => !item.hidden && (!restricted || /\.pdb$/i.test(item.file)))
      .map(item => ({ id: item.id, file: item.file, name: item.name, kind: item.kind, artifactType: item.artifactType })))
  }, [workspace, workspaceRevision, restricted])

  useEffect(() => {
    const state = workspace?.toolState?.dvbfixer ?? {}
    setInputFile(state.inputFile || '')
    setInputsByCommand(state.inputsByCommand || {})
    setValues(formValues(commands, state.values || {}))
    if (state.category) setCategory(state.category)
  // Restore once when switching workspaces; autosave updates must not reset in-progress edits.
  // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [workspace?.id])

  useEffect(() => {
    if (!workspace) return
    updateToolState('dvbfixer', { inputFile, inputsByCommand, values, category })
  // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [inputFile, inputsByCommand, values, category])

  // Keep the input dropdown in sync with the currently-loaded structure in
  // the PRIMARY 3D viewer. When the user loads / switches structures, the
  // DVBFixer input auto-updates to match. The user can still pick something
  // else from the dropdown manually.
  const primaryFileName = useStructureStore((s) => s.fileName)
  const userPickedInputRef = useRef(false)
  useEffect(() => {
    if (!primaryFileName) return
    // Only auto-sync if the user hasn't manually picked something different.
    if (!userPickedInputRef.current || inputFile === '') {
      setInputFile(primaryFileName)
    }
  }, [primaryFileName, inputFile])

  // Fallback default on first load if there's no primary structure: pick
  // a non-dvb root file.
  useEffect(() => {
    if (inputFile === '' && structures.length > 0 && !primaryFileName) {
      const pick = structures.find(d => inputFormat('', 'input').test(d.file))
      if (pick) setInputFile(pick.file)
    }
  }, [structures, inputFile, primaryFileName])

  const handleInputFileChange = useCallback((file: string) => {
    userPickedInputRef.current = true
    setInputFile(file)
  }, [])

  useEffect(() => {
    const index = visibleCommands.findIndex(command => command.name === pendingToolRef.current)
    setTabIdx(index >= 0 ? index : 0)
    pendingToolRef.current = null
  }, [category, visibleCommands])

  useEffect(() => {
    if (categories.length && !categories.includes(category)) {
      setCategory(resolveToolCategory(category, categories))
    }
  }, [categories, category])

  const setFlagValue = useCallback((cmd: string, flag: string, v: any) => {
    const command = commands.find(item => item.name === cmd)
    const selected = command?.flags.find(item => item.flag === flag)
    setValues(prev => {
      const next = { ...(prev[cmd] ?? {}), [flag]: v }
      if (v && selected?.exclusiveGroup) {
        for (const peer of command?.flags ?? []) {
          if (peer.flag !== flag && peer.exclusiveGroup === selected.exclusiveGroup) {
            next[peer.flag] = false
          }
        }
      }
      return { ...prev, [cmd]: next }
    })
  }, [commands])

  const setInputValue = useCallback((cmd: string, dest: string, value: string | string[]) => {
    setInputsByCommand(prev => ({ ...prev, [cmd]: { ...(prev[cmd] ?? {}), [dest]: value } }))
  }, [])

  /* ── Model tab: per-chain FASTA inputs ─────────────────────────────
   * The model command takes --fasta <path>. To save users the hassle
   * of writing a FASTA file themselves, we render a textarea per chain
   * of the loaded primary structure. The contents are concatenated into
   * a real FASTA string and shipped as `fastaContent` in the request
   * body; the backend writes it to a file beside the output and injects
   * `--fasta <path>` into the args automatically.
   */
  const primaryChains = useStructureStore((s) => s.chains)
  const primaryFileNameStore = useStructureStore((s) => s.fileName)
  const inputMatchesLoaded = !!primaryFileNameStore && primaryFileNameStore === inputFile

  // Polypeptide chains only; drops water/ion/glycan etc.
  const seqChains = useMemo(() => {
    if (!inputMatchesLoaded) return []
    return filterSequenceableChains(primaryChains)
  }, [primaryChains, inputMatchesLoaded])

  // Map<chainId, sequence string>. Edited by the user.
  const [fastaByChain, setFastaByChain] = useState<Record<string, string>>({})
  // Snapshot of the LAST Parse from PDB output per chain, used to gate
  // inline missing-residue highlighting. As long as the textarea value
  // equals this snapshot, the underlay renders per-character colors;
  // once the user edits, the box reverts to plain text so user-typed
  // characters don't get mis-classified as "missing".
  const [parsedSequenceByChain, setParsedSequenceByChain] = useState<Record<string, string>>({})
  const [presentMapByChain, setPresentMapByChain] = useState<Record<string, boolean[]>>({})

  // Reset when the user switches inputs (different structure → different chains).
  useEffect(() => {
    setFastaByChain({})
    setParsedSequenceByChain({})
    setPresentMapByChain({})
  }, [inputFile])

  const parseFromPdb = useCallback(() => {
    if (seqChains.length === 0) return
    const next: Record<string, string> = {}
    const parsed: Record<string, string> = {}
    const present: Record<string, boolean[]> = {}
    for (const c of seqChains) {
      // Use the full SEQRES-aware sequence (chainToSequence maps every
      // compId to a 1-letter code; SEQRES-only residues get included
      // since they're already in c.residues with present:false).
      const seq = chainToSequence(c.residues)
      next[c.id] = seq
      parsed[c.id] = seq
      // Treat undefined as present (only mark explicit `false` as missing);
      // filterSequenceableChains widens the residue type via its generic,
      // so TS can't see ChainData's `present: boolean` guarantee.
      present[c.id] = c.residues.map(r => (r as { present?: boolean }).present !== false)
    }
    setFastaByChain(next)
    setParsedSequenceByChain(parsed)
    setPresentMapByChain(present)
  }, [seqChains])

  const setChainFasta = useCallback((chainId: string, value: string) => {
    setFastaByChain(prev => ({ ...prev, [chainId]: value }))
  }, [])

  // Build the FASTA file content from the per-chain text fields. One
  // record per chain that has non-empty content. Wraps sequences at
  // 60 chars per FASTA convention. Returns '' when no chain is set
  // (no content shipped).
  const buildFastaContent = useCallback((): string => {
    const parts: string[] = []
    const inputBase = inputFile.replace(/\.(pdb|cif|mmcif)$/i, '').replace(/.*\//, '')
    for (const c of seqChains) {
      const raw = (fastaByChain[c.id] ?? '').replace(/\s+/g, '')
      if (raw.length === 0) continue
      parts.push(`>${inputBase}_${c.id}`)
      for (let i = 0; i < raw.length; i += 60) parts.push(raw.slice(i, i + 60))
    }
    return parts.length === 0 ? '' : parts.join('\n') + '\n'
  }, [seqChains, fastaByChain, inputFile])

  const inputOptions = useMemo(() => structures.filter(s => s.kind !== 'folder' && !!s.file), [structures])
  const selectedInputs = useMemo(() => {
    const selected: Record<string, string | string[]> = {}
    if (!activeCmd) return selected
    for (const [index, input] of activeCmd.inputs.entries()) {
      const saved = inputsByCommand[activeCmd.name]?.[input.dest]
      if (input.dest === 'component') {
        selected.component = typeof saved === 'string' ? saved : ''
        continue
      }
      if (activeCmd.name === 'msa' && activeValues['--list-engines']) continue
      const valid = (file: string) => inputFormat(activeCmd.name, input.dest).test(file) &&
        inputOptions.some(option => option.file === file)
      if (input.multi) selected[input.dest] = Array.isArray(saved) ? saved.filter(valid) : []
      else {
        const file = index === 0 ? inputFile : saved
        if (typeof file === 'string' && valid(file)) selected[input.dest] = file
      }
    }
    return selected
  }, [activeCmd, activeValues, inputsByCommand, inputFile, inputOptions])
  const handleRun = useCallback(async () => {
    if (!activeCmd || !workspace || runBlocked || submitInFlightRef.current) return
    const runInputs = { ...selectedInputs }
    if (activeCmd.name === 'salign' && Array.isArray(runInputs.template)) {
      const chains = inputsByCommand.salign ?? {}
      if (runInputs.template.length < 2) { setError('Select at least two templates'); return }
      if (activeValues['--engine'] !== 'modeller' && runInputs.template.some(file => !chains[`chain:${file}`])) {
        setError('Enter a chain ID for each template'); return
      }
      runInputs.template = runInputs.template.map(file => chains[`chain:${file}`] ? `${file}:${chains[`chain:${file}`]}` : file)
    }
    const missing = activeCmd.inputs.find(input => input.required && (
      runInputs[input.dest] === undefined || runInputs[input.dest] === '' ||
      (Array.isArray(runInputs[input.dest]) && runInputs[input.dest].length === 0)
    ))
    if (missing) { setError(`${missing.label} is required`); return }
    submitInFlightRef.current = true
    setSubmitting(true)
    setError(null)
    setResult(null)
    const runEpoch = workspaceEpochRef.current
    const startedView = { file: useStructureStore.getState().fileName, input: inputFile }
    try {
      if (activeCmd.name === 'atom-names') {
        setNamingResult(null)
        const response = await runNamingConversion(workspace.id, inputFile, workspace.artifacts, activeValues, async file => {
          const fetched = await apiFetch(workspaceFileUrl(workspace.id, file), { cache: 'no-store' })
          if (!fetched.ok) throw new Error(`Cannot read variant overrides: HTTP ${fetched.status}`)
          const text = await fetched.text()
          if (text.length > 1024 * 1024) throw new Error('Variant overrides JSON exceeds 1 MiB')
          return JSON.parse(text)
        })
        if (runEpoch !== workspaceEpochRef.current || useWorkspaceStore.getState().active?.id !== workspace.id) return
        const { result: naming, outputArtifact } = response
        setNamingResult({
          jobId: response.operationId, workspaceId: workspace.id, ok: true, command: 'atom-names',
          outputFile: outputArtifact?.file || '', outputDir: '', stdout: '', stderr: '', exitCode: 0,
          reports: [{ file: 'Naming conversion', inline: true,
            text: JSON.stringify({ dryRun: activeValues['--dry-run'] === true, summary: naming.summary,
              diagnostics: naming.diagnostics.slice(0, 40), changes: naming.changes.slice(0, 40),
              omittedDiagnostics: Math.max(0, naming.diagnostics.length - 40),
              omittedChanges: Math.max(0, naming.changes.length - 40) }, null, 2),
            truncated: false,
          }],
        })
        if (outputArtifact) {
          try {
            const refreshed = await reloadWorkspace()
            if (runEpoch !== workspaceEpochRef.current) return
            await loadOutputStructure(workspace.id, outputArtifact.file, refreshed?.artifacts.find(item => item.id === outputArtifact.id))
          } catch (reason) {
            if (runEpoch === workspaceEpochRef.current) setNamingResult(current => current ? {
              ...current, stderr: `Output saved, but could not refresh/load it: ${reason instanceof Error ? reason.message : String(reason)}`,
            } : current)
          }
        }
        return
      }
      // For the `model` tab, materialise the per-chain text inputs into
      // a real FASTA string; backend writes it to a file and injects
      // --fasta automatically. Empty string = nothing shipped (backend
      // ignores).
      const fastaContent = activeCmd.name === 'model' && !activeValues['--fasta'] ? buildFastaContent() : ''
      const { data, error: apiError, response } = await v1Client.POST(
        '/api/v1/workspaces/{workspaceId}/jobs', {
        params: { path: { workspaceId: workspace.id } },
        body: createManagedJobRequest(activeCmd.name, {
          workspaceId: workspace.id,
          inputFile: activeCmd.inputs[0] && !activeCmd.inputs[0].multi && activeCmd.inputs[0].dest !== 'component'
            ? String(runInputs[activeCmd.inputs[0].dest] || '') : '',
          inputs: runInputs,
          values: workflowValues(activeCmd.name, activeValues),
          fastaContent,
        }),
      })
      if (runEpoch !== workspaceEpochRef.current) return
      if (apiError) {
        setError(apiError.error.message || `HTTP ${response.status}`)
      } else {
        submittedViewRef.current.set((data as ManagedJobRecord).id, startedView)
        setJob(data as ManagedJobRecord)
      }
    } catch (e: any) {
      if (runEpoch === workspaceEpochRef.current) {
        if (activeCmd.name === 'atom-names') setNamingResult({
          jobId: '', workspaceId: workspace.id, ok: false, command: 'atom-names',
          outputFile: '', outputDir: '', stdout: '', stderr: e.message ?? String(e), exitCode: -1,
        })
        else setError(e.message ?? String(e))
      }
    } finally {
      submitInFlightRef.current = false
      setSubmitting(false)
    }
  }, [activeCmd, inputFile, selectedInputs, inputsByCommand, activeValues, buildFastaContent, runBlocked, workspace, reloadWorkspace, loadOutputStructure])

  const cancelJob = useCallback(async () => {
    if (!toolJob || !workspace || !isActiveManagedJob(toolJob) || cancelling) return
    setCancelling(true)
    setError(null)
    try {
      const { data, error: apiError, response } = await v1Client.DELETE(
        '/api/v1/workspaces/{workspaceId}/jobs/{jobId}', {
          params: { path: { workspaceId: workspace.id, jobId: toolJob.id } },
        },
      )
      if (apiError) throw new Error(apiError.error.message || `Cancel: HTTP ${response.status}`)
      setJob(data as ManagedJobRecord)
    } catch (reason: any) {
      setError(reason.message || String(reason))
      setCancelling(false)
    }
  }, [cancelling, toolJob, workspace])


  if (commands.length === 0) {
    return (
      <Box sx={{ p: 2, display: 'flex', flexDirection: 'column', gap: 1 }}>
        <CircularProgress size={20} />
        <Typography variant="caption" color="text.secondary">
          Loading DVBFixer command specs…
        </Typography>
        <Typography variant="caption" color="text.secondary">
          If this never finishes, check that the dev server has access to <code>/api/dvbfixer-spec</code>.
        </Typography>
      </Box>
    )
  }

  return (
    <Box sx={{ display: 'flex', flexDirection: 'column', height: '100%', minWidth: 0, minHeight: 0 }}>
      <Box sx={panelToolbarSx}>
        <ToolGroupMenu commands={commands} category={category} activeTool={activeCmd?.name}
          onSelect={(nextCategory, tool) => {
            if (nextCategory === category) setTabIdx(visibleCommands.findIndex(command => command.name === tool))
            else { pendingToolRef.current = tool; setCategory(nextCategory) }
          }} />
      </Box>
      {/* Command tabs */}
      <Tabs
        value={tabIdx}
        onChange={(_e, v) => setTabIdx(v)}
        variant="scrollable"
        scrollButtons="auto"
        sx={{
          borderBottom: 1, borderColor: 'divider',
        }}
      >
        {visibleCommands.map(c => (<Tab key={c.name} label={c.label} />))}
      </Tabs>

      {/* Body */}
      <Box sx={{ flex: 1, overflow: 'auto', p: 1.5, display: 'flex', flexDirection: 'column', gap: 1.5 }}>
        {activeCmd?.name === 'altlocs' ? <AltlocPanel key={workspace?.id || 'no-workspace'} /> : activeCmd && (
          <>
            <Typography variant="caption" sx={{ color: 'text.secondary' }}>
              {activeCmd.description}
            </Typography>
            {!!activeCmd.unavailable?.length && <details>
              <summary>OneQ limits and server-managed options</summary>
              {activeCmd.unavailable.map(([reason, flags]) => <Typography key={reason} component="p" variant="caption">
                {reason}: <code>{flags.join(', ')}</code>
              </Typography>)}
            </details>}

            <Box sx={formActionRowSx}>
              {activeCmd.inputs.map((input, index) => {
                const multiple = input.multi || input.nargs === '+' || input.nargs === '*'
                const current = selectedInputs[input.dest] ?? (multiple ? [] : '')
                if (input.dest === 'component') return <TextField key={input.dest} label="CCD component ID"
                  size="small" sx={commandInputSx} value={current} placeholder="FAD"
                  onChange={event => setInputValue(activeCmd.name, input.dest, event.target.value)} />
                if (activeCmd.name === 'msa' && activeValues['--list-engines']) return null
                return (
                  <FormControl key={input.dest} size="small" sx={commandInputSx}>
                    <InputLabel sx={{ fontSize: '0.75rem' }}>{input.label}</InputLabel>
                    <Select
                      multiple={multiple}
                      label={input.label}
                      value={current}
                      onChange={(event) => {
                        const value = event.target.value as string | string[]
                        if (index === 0 && !multiple) handleInputFileChange(value as string)
                        else setInputValue(activeCmd.name, input.dest, value)
                      }}
                      sx={{ fontSize: '0.75rem' }}
                    >
                      {inputOptions.filter(s => inputFormat(activeCmd.name, input.dest).test(s.file)).map(s => (
                        <MenuItem key={s.file} value={s.file} sx={{ fontSize: '0.75rem' }}>
                          {s.file}
                        </MenuItem>
                      ))}
                    </Select>
                    {input.help && <Typography variant="caption" sx={{ color: 'text.secondary', mt: 0.25, fontSize: '0.65rem' }}>{input.help}</Typography>}
                  </FormControl>
                )
              })}

              {activeCmd.name === 'salign' && Array.isArray(selectedInputs.template) && selectedInputs.template.map(file =>
                <TextField key={file} size="small" sx={commandInputSx} label={`Chain: ${file}`} title={file}
                  value={inputsByCommand.salign?.[`chain:${file}`] ?? ''}
                  onChange={event => {
                    if (/^[A-Za-z0-9]?$/.test(event.target.value)) setInputValue('salign', `chain:${file}`, event.target.value)
                  }} />)}
              <Box sx={commandActionGroupSx}>
                <Tooltip title="Reload command specs (pick up new DVBFixer subcommands without page reload)">
                  <IconButton aria-label="Reload command specifications" size="small" onClick={() => { fetchSpec(); reloadWorkspace().catch(() => {}) }}>
                    <RefreshIcon />
                  </IconButton>
                </Tooltip>
                {toolJobActive && (
                  <Button color="error" variant="outlined" disabled={cancelling} onClick={cancelJob}
                    startIcon={cancelling ? <CircularProgress size={12} /> : <CancelIcon />}>
                    {cancelling ? 'Cancelling…' : 'Cancel'}
                  </Button>
                )}
                <Button
                  sx={primaryActionSx}
                  variant="contained"
                  size="small"
                  disabled={runBlocked || submitting || activeCmd.inputs.some(input => input.required &&
                    !selectedInputs[input.dest]?.length)}
                  onClick={handleRun}
                  startIcon={toolJobActive || submitting ? <CircularProgress size={12} sx={{ color: 'white' }} /> : <PlayArrowIcon sx={{ fontSize: 16 }} />}
                >
                  Run {activeCmd.label}
                </Button>
              </Box>
            </Box>
            {toolJob && <Box sx={{ display: 'flex', alignItems: 'center' }}>
              <Chip
                label={managedJobStatusLabel(toolJob)}
                color={toolJob.status === 'succeeded' ? 'success' : toolJob.status === 'failed' ? 'error' : toolJob.status === 'cancelled' ? 'default' : 'info'}
                size="small"
              />
            </Box>}
            {namingToolResult && <Chip label={namingToolResult.ok ? 'Succeeded' : 'Failed'} color={namingToolResult.ok ? 'success' : 'error'} size="small" sx={{ alignSelf: 'flex-start' }} />}

            {error && <Alert severity="error" sx={{ py: 0.25, fontSize: '0.75rem' }}>{error}</Alert>}

            {jobActive && job?.command !== activeCmd.name && <Typography variant="caption" color="text.secondary">
              {job?.command} is running independently. Diagnostics can run alongside a scientific workflow; other workflows wait until it finishes.
            </Typography>}
            {!toolJob && !namingToolResult && !submitting && <Typography variant="caption" color="text.secondary">No runs yet for {activeCmd.label} in this workspace.</Typography>}
            {toolJob && !isActiveManagedJob(toolJob) && !toolResult && !error && <Typography variant="caption" color="text.secondary">Loading output for {activeCmd.label}…</Typography>}
            {toolResult && <ToolOutput stdout={toolResult.stdout} stderr={toolResult.stderr} reports={toolResult.reports}
              diffusion={toolJob?.diffusion}
              outputFile={toolResult.outputFile}
              onOpenFile={toolResult ? file => {
                useWorkspaceStore.getState().setTextPreview({ workspaceId: toolResult.workspaceId, file, name: file.split('/').pop() || file })
                window.dispatchEvent(new Event('dvbfixer:open-text-viewer'))
              } : undefined}
              onOpenLog={toolJob ? stream => {
                useWorkspaceStore.getState().setTextPreview({
                  workspaceId: toolJob.workspaceId,
                  file: stream === 'stdout' ? toolJob.stdoutLog : toolJob.stderrLog,
                  name: `${toolJob.command} · ${stream === 'stdout' ? 'Output' : 'Diagnostics & messages'}`,
                })
                window.dispatchEvent(new Event('dvbfixer:open-text-viewer'))
              } : undefined}
            />}

            <Divider />

            {/* Model tab — per-chain FASTA inputs. Renders ONLY for the
             *  `model` command. The user pastes / parses one sequence per
             *  chain; on Run those get concatenated into a FASTA file
             *  passed via --fasta. */}
            {activeCmd.name === 'model' && !activeValues['--fasta'] && (
              <Box sx={{ display: 'flex', flexDirection: 'column', gap: 1 }}>
                <Box sx={{ ...formActionRowSx, alignItems: 'center' }}>
                  <Typography variant="caption" sx={{ fontWeight: 700, color: 'text.secondary' }}>
                    Sequences per chain (--fasta)
                  </Typography>
                  <Box sx={{ flex: 1 }} />
                  <Tooltip title={inputMatchesLoaded
                    ? 'Populate the boxes below with sequences extracted from the loaded structure (SEQRES + ATOM merged via extractChains).'
                    : 'Load this structure into the primary 3D viewer first to enable parsing.'}>
                    <span>
                      <Button
                        size="small"
                        variant="outlined"
                        onClick={parseFromPdb}
                        disabled={!inputMatchesLoaded || seqChains.length === 0}
                      >
                        Parse from PDB
                      </Button>
                    </span>
                  </Tooltip>
                  <Tooltip title="Clear all chain boxes">
                    <span>
                      <Button
                        size="small"
                        variant="text"
                        onClick={() => {
                          setFastaByChain({})
                          setParsedSequenceByChain({})
                          setPresentMapByChain({})
                        }}
                        disabled={Object.keys(fastaByChain).length === 0}
                      >
                        Clear
                      </Button>
                    </span>
                  </Tooltip>
                </Box>

                {!inputMatchesLoaded && (
                  <Alert severity="info" sx={{ py: 0.25, fontSize: '0.7rem' }}>
                    Load the selected input into the primary 3D viewer to
                    edit per-chain sequences. (Currently the loaded
                    structure differs from the picked DVBFixer input —
                    the chain list isn't known.) You can still leave
                    everything empty and dvbfixer will fall back to
                    SEQRES from the input PDB.
                  </Alert>
                )}

                {inputMatchesLoaded && seqChains.length === 0 && (
                  <Alert severity="info" sx={{ py: 0.25, fontSize: '0.7rem' }}>
                    No polypeptide chains detected in the loaded
                    structure — nothing to feed into --fasta.
                  </Alert>
                )}

                {seqChains.length > 0 && (
                  <Box sx={{ display: 'grid', gridTemplateColumns: 'repeat(auto-fill, minmax(280px, 1fr))', gap: 1 }}>
                    {seqChains.map(c => {
                      const value = fastaByChain[c.id] ?? ''
                      const len = value.replace(/\s+/g, '').length
                      return (
                        <HighlightedFastaInput
                          key={c.id}
                          label={`Chain ${c.id}${len > 0 ? ` · ${len} aa` : ''}`}
                          value={value}
                          onChange={(v) => setChainFasta(c.id, v)}
                          placeholder="Paste single-letter sequence (or click Parse from PDB)"
                          parsedSequence={parsedSequenceByChain[c.id]}
                          presentMap={presentMapByChain[c.id]}
                          minRows={4}
                        />
                      )
                    })}
                  </Box>
                )}
              </Box>
            )}

            {/* CLI fields retain argparse's semantic argument groups. */}
            {activeCmd.groups.map(group => {
              const fields = group.fields
                .map(flag => activeCmd.flags.find(field => field.flag === flag))
                .filter((field): field is FlagDef => !!field)
                .filter(field => !(activeCmd.name === 'atom-names' && field.flag === '--verbose'))
                .filter(field => workflowOptionActive(activeCmd.name, field.flag, activeValues))
              if (fields.length === 0) return null
              return (
                <Box key={group.name} sx={{ border: 1, borderColor: 'divider', borderRadius: 1, p: 1 }}>
                  <Typography variant="caption" sx={{ display: 'block', fontWeight: 700, mb: 1 }}>
                    {group.name}
                  </Typography>
                  <Box sx={{ display: 'grid', gridTemplateColumns: 'repeat(auto-fill, minmax(220px, 1fr))', gap: 1.5 }}>
                    {fields.map(field => (
                      <Box key={field.flag} data-cli-flag={field.flag} sx={{ minWidth: 0 }}>
                      <FlagControl
                        flag={field}
                        value={activeValues[field.flag]}
                        artifactOptions={inputOptions}
                        onChange={(value) => setFlagValue(activeCmd.name, field.flag, value)}
                      />
                      {field.type !== 'bool' && <Typography component="div" variant="caption" color="text.secondary"
                        sx={{ fontFamily: 'monospace', fontSize: '0.65rem' }}>{field.flag}</Typography>}
                      </Box>
                    ))}
                  </Box>
                </Box>
              )
            })}

          </>
        )}
      </Box>
    </Box>
  )
}

function FlagControl({ flag, value, artifactOptions, onChange }: {
  flag: FlagDef
  value: any
  artifactOptions: StructureEntry[]
  onChange: (v: any) => void
}) {
  if (flag.type === 'bool') {
    return (
      <FormControlLabel
        control={
          <Checkbox
            size="small"
            checked={value === true}
            onChange={(e) => onChange(e.target.checked)}
          />
        }
        label={
          <Box>
            <Typography variant="caption" sx={{ display: 'block', fontSize: '0.75rem' }}>
              {flag.label}
            </Typography>
            <Typography variant="caption" sx={{ color: 'text.secondary', fontFamily: 'monospace', fontSize: '0.65rem' }}>
              {flag.flag}{flag.falseFlag && ` / ${flag.falseFlag}`}
            </Typography>
            {flag.help && <Typography variant="caption" sx={{ display: 'block', color: 'text.secondary', fontSize: '0.65rem' }}>
              {flag.help}
            </Typography>}
          </Box>
        }
        sx={{ alignItems: 'flex-start', m: 0 }}
      />
    )
  }
  if (flag.type === 'artifact') {
    const multiple = flag.repeatable || flag.multi
    return (
      <FormControl size="small" fullWidth>
        <InputLabel sx={{ fontSize: '0.75rem' }}>{flag.label}</InputLabel>
        <Select
          multiple={multiple}
          label={flag.label}
          value={value ?? (multiple ? [] : '')}
          onChange={(event) => onChange(event.target.value)}
          sx={{ fontSize: '0.75rem' }}
        >
          {['--dat', '--fasta', '--variant-overrides'].includes(flag.flag) && <MenuItem value="">Auto</MenuItem>}
          {artifactOptions.filter(option => inputFormat('', flag.flag).test(option.file)).map(option => (
            <MenuItem key={option.file} value={option.file} sx={{ fontSize: '0.75rem' }}>
              {option.file}
            </MenuItem>
          ))}
        </Select>
        {flag.help && <Typography variant="caption" sx={{ color: 'text.secondary', mt: 0.25, fontSize: '0.65rem' }}>{flag.help}</Typography>}
      </FormControl>
    )
  }
  if (flag.type === 'select') {
    return (
      <FormControl size="small" fullWidth>
        <InputLabel sx={{ fontSize: '0.75rem' }}>{flag.label}</InputLabel>
        <Select
          label={flag.label}
          multiple={flag.repeatable === true}
          value={flag.repeatable ? (Array.isArray(value) ? value : value ? [value] : []) : value ?? ''}
          onChange={(e) => onChange(e.target.value)}
          sx={{ fontSize: '0.75rem' }}
        >
          {!flag.repeatable && !flag.required && flag.default === undefined && <MenuItem value="">Auto</MenuItem>}
          {(flag.options ?? []).map(opt => (
            <MenuItem key={String(opt)} value={opt} sx={{ fontSize: '0.75rem' }}>{opt}</MenuItem>
          ))}
        </Select>
        {flag.help && <Typography variant="caption" sx={{ color: 'text.secondary', mt: 0.25, fontSize: '0.65rem' }}>{flag.help}</Typography>}
      </FormControl>
    )
  }
  // number / text
  return (
    <TextField
      size="small"
      fullWidth
      label={flag.flag === '--diffusion-seed' ? 'Seeds' : flag.label}
      value={value ?? ''}
      onChange={(e) => onChange(flag.type === 'number' && !flag.repeatable ? (e.target.value === '' ? '' : Number(e.target.value)) : e.target.value)}
      type={flag.type === 'number' && !flag.repeatable ? 'number' : 'text'}
      slotProps={{
        ...(flag.type === 'number' ? { htmlInput: { step: flag.step, min: flag.min, max: flag.max } } : {}),
        inputLabel: { sx: { fontSize: '0.75rem' } },
      }}
      error={flag.flag === '--diffusion-seed' && !!diffusionSeedError(value)}
      helperText={flag.flag === '--diffusion-seed'
        ? diffusionSeedError(value) || 'Comma- or space-separated, e.g. 1, 17, 148 or 1 17 148. Default: 7. Each seed requests a candidate; timeout covers the whole run.'
        : flag.repeatable ? `${flag.help ?? ''} Separate entries with ${flag.flag === '--scope-boundary' ? 'semicolons' : 'commas'}.` : flag.help}
      sx={{ '& .MuiInputBase-input': { fontSize: '0.75rem' }, '& .MuiFormHelperText-root': { fontSize: '0.65rem' } }}
    />
  )
}
