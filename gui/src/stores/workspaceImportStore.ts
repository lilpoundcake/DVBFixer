import { create } from 'zustand'
import { apiFetch } from '../lib/api-client'
import { useWorkspaceStore, type WorkspaceArtifact } from './workspaceStore'
import { useStructureStore } from './structureStore'

type PdbSource = { id: string; format: string; assembly: number }
type Source = File | PdbSource
type Status = 'Queued' | 'Uploading' | 'Fetching' | 'Processing' | 'Completed' | 'Failed' | 'Cancelled'
export interface Transfer {
  id: number
  workspaceId: string
  workspaceName: string
  name: string
  size?: number
  loaded: number
  status: Status
  started?: number
  finished?: number
  rate?: number
  error?: string
  retrySource?: Source
}
type Notify = (name: string, status: string) => void
interface WorkspaceImportState {
  importing: boolean
  transfers: Transfer[]
  runBatch: (sources: Source[], notify?: Notify) => Promise<{ artifacts: WorkspaceArtifact[]; success: boolean }>
  cancel: (id: number) => void
  retry: (id: number) => void
  clearFinished: () => void
  importFiles: (files: Iterable<File>) => Promise<boolean>
}

let nextId = 0
const controllers = new Map<number, AbortController>()
const message = (error: unknown) => error instanceof Error ? error.message : String(error)

/** Transfer history belongs to this tab, independently of docked panel lifetimes. */
export const useWorkspaceImportStore = create<WorkspaceImportState>((set, get) => ({
  importing: false,
  transfers: [],
  cancel: id => {
    const item = get().transfers.find(t => t.id === id)
    if (item?.status === 'Queued' || item?.status === 'Uploading' || item?.status === 'Fetching') {
      controllers.get(id)?.abort()
      set(state => ({ transfers: state.transfers.map(t => t.id === id
        ? { ...t, status: 'Cancelled', finished: Date.now() } : t) }))
    }
  },
  retry: id => {
    const item = get().transfers.find(t => t.id === id)
    if (!item?.retrySource || get().importing || useWorkspaceStore.getState().active?.id !== item.workspaceId) return
    const source = item.retrySource
    set(state => ({ transfers: state.transfers.filter(t => t.id !== id) }))
    void get().runBatch([source])
  },
  clearFinished: () => set(state => ({ transfers: state.transfers.filter(t => !t.finished) })),
  importFiles: async files => (await get().runBatch(Array.from(files))).success,
  runBatch: async (sources, notify) => {
    const artifacts: WorkspaceArtifact[] = []
    const rejected = { artifacts, success: false }
    if (!sources.length || get().importing) return rejected
    const workspace = useWorkspaceStore.getState()
    const destination = workspace.active
    const { setError } = useStructureStore.getState()
    if (!destination) {
      setError('Select or create a workspace before importing files')
      return rejected
    }
    if (destination.effectiveRole === 'reader') {
      setError('This workspace is read-only')
      return rejected
    }
    const batch = sources.map(source => {
      const controller = new AbortController()
      const id = ++nextId
      controllers.set(id, controller)
      const item: Transfer = { id, workspaceId: destination.id, workspaceName: destination.name,
        name: 'id' in source ? source.id : source.name, size: 'id' in source ? undefined : source.size,
        loaded: 0, status: 'Queued' }
      return { item, source, controller }
    })
    set(state => ({ importing: true, transfers: [...batch.map(b => b.item), ...state.transfers] }))
    const patch = (id: number, values: Partial<Transfer>) => set(state => ({
      transfers: state.transfers.map(t => t.id === id ? { ...t, ...values } : t),
    }))
    setError(null)
    let failure: string | null = null
    try {
      await workspace.save()
      const base = `/api/workspaces/${encodeURIComponent(destination.id)}`
      for (const { item, source, controller } of batch) {
        const { id, name } = item
        const { signal } = controller
        if (signal.aborted) { notify?.(name, 'Cancelled'); continue }
        const remote = 'id' in source
        const started = Date.now()
        patch(id, { status: remote ? 'Fetching' : 'Uploading', started })
        notify?.(name, 'Downloading…')
        try {
          const response = remote
            ? await apiFetch(`${base}/fetch-pdb`, {
              method: 'POST', signal, headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(source),
            })
            : await apiFetch(`${base}/import`, {
              method: 'POST', signal, headers: { 'X-File-Name': encodeURIComponent(name) }, body: source,
            }, loaded => {
              if (signal.aborted) return
              const elapsed = Date.now() - started
              patch(id, { loaded, status: loaded >= source.size ? 'Processing' : 'Uploading',
                rate: elapsed >= 250 ? loaded * 1000 / elapsed : undefined })
            })
          const body = await response.json().catch(() => null)
          if (!response.ok || !body?.file) throw new Error(body?.error?.message || body?.error || `Import failed: ${name} (HTTP ${response.status})`)
          artifacts.push(body)
          patch(id, { status: 'Completed', loaded: item.size ?? 0, finished: Date.now() })
          notify?.(name, 'Imported')
        } catch (error) {
          if (signal.aborted) { notify?.(name, 'Cancelled'); continue }
          const reason = message(error)
          failure ||= reason
          patch(id, { status: 'Failed', error: reason, finished: Date.now(), retrySource: source })
          notify?.(name, reason)
        }
      }
    } catch (error) {
      failure = message(error)
      for (const { item, source, controller } of batch) {
        if (!controller.signal.aborted) patch(item.id, { status: 'Failed', error: failure, finished: Date.now(), retrySource: source })
      }
    } finally {
      for (const { item } of batch) controllers.delete(item.id)
      // A partial import is still real data. Refresh it even if a later file
      // failed, but never reload a different workspace selected mid-upload.
      try {
        if (artifacts.length && useWorkspaceStore.getState().active?.id === destination.id) await workspace.reload()
        if (artifacts.length) await workspace.refresh()
      } catch (error) {
        failure ||= error instanceof Error ? error.message : String(error)
      }
      set(state => ({ importing: false, transfers: state.transfers.slice(0, 100) }))
    }
    if (failure) setError(failure)
    return { artifacts, success: !failure && artifacts.length === sources.length }
  },
}))
