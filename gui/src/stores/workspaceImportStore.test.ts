import { beforeEach, describe, expect, it, vi } from 'vitest'
import { useWorkspaceImportStore } from './workspaceImportStore'

const { state, apiFetch, setError } = vi.hoisted(() => ({
  state: {
    active: null as null | { id: string; effectiveRole: string },
    save: vi.fn(), reload: vi.fn(), refresh: vi.fn(),
  },
  apiFetch: vi.fn(), setError: vi.fn(),
}))
vi.mock('./workspaceStore', () => ({ useWorkspaceStore: { getState: () => state } }))
vi.mock('./structureStore', () => ({ useStructureStore: { getState: () => ({ setError }) } }))
vi.mock('../lib/api-client', () => ({ apiFetch }))

const files = () => [new File(['ATOM'], 'one.pdb'), new File(['>A'], 'two.fasta')]

describe('workspace file import', () => {
  beforeEach(() => {
    vi.resetAllMocks()
    state.active = { id: 'project-a', effectiveRole: 'owner' }
    useWorkspaceImportStore.setState({ importing: false, transfers: [] })
    apiFetch.mockResolvedValue({ ok: true, json: async () => ({ file: 'files/imports/one.pdb' }) })
  })

  it('imports every file into the active project without requiring a viewer', async () => {
    const batch = files()
    expect(await useWorkspaceImportStore.getState().importFiles(batch)).toBe(true)
    expect(state.save).toHaveBeenCalledOnce()
    expect(apiFetch).toHaveBeenCalledTimes(2)
    expect(apiFetch).toHaveBeenNthCalledWith(1, '/api/workspaces/project-a/import', {
      method: 'POST', signal: expect.any(AbortSignal), headers: { 'X-File-Name': 'one.pdb' }, body: batch[0],
    }, expect.any(Function))
    expect(state.reload).toHaveBeenCalledOnce()
    expect(state.refresh).toHaveBeenCalledOnce()
    expect(useWorkspaceImportStore.getState().importing).toBe(false)
  })

  it.each(['missing', 'reader'])('does not upload into a %s workspace', async kind => {
    state.active = kind === 'missing' ? null : { id: 'project-a', effectiveRole: 'reader' }
    expect(await useWorkspaceImportStore.getState().importFiles(files())).toBe(false)
    expect(apiFetch).not.toHaveBeenCalled()
    expect(setError).toHaveBeenCalledWith(expect.any(String))
  })

  it('pins the destination and does not reload a workspace selected mid-import', async () => {
    apiFetch.mockImplementation(async () => {
      state.active = { id: 'project-b', effectiveRole: 'owner' }
      return { ok: true, json: async () => ({ file: 'files/imports/one.pdb' }) }
    })
    await useWorkspaceImportStore.getState().importFiles(files())
    expect(apiFetch.mock.calls.map(call => call[0])).toEqual([
      '/api/workspaces/project-a/import', '/api/workspaces/project-a/import',
    ])
    expect(state.reload).not.toHaveBeenCalled()
    expect(state.refresh).toHaveBeenCalledOnce()
  })

  it('refreshes partial uploads and preserves the error', async () => {
    apiFetch.mockResolvedValueOnce({ ok: true, json: async () => ({ file: 'files/imports/one.pdb' }) })
      .mockResolvedValueOnce({ ok: false, json: async () => ({ error: 'Quota exceeded' }) })
    expect(await useWorkspaceImportStore.getState().importFiles(files())).toBe(false)
    expect(state.reload).toHaveBeenCalledOnce()
    expect(setError).toHaveBeenLastCalledWith('Quota exceeded')
    expect(useWorkspaceImportStore.getState().importing).toBe(false)
  })

  it('rejects a second batch while an import is in progress', async () => {
    let finish!: () => void
    state.save.mockImplementationOnce(() => new Promise<void>(resolve => { finish = resolve }))
    const first = useWorkspaceImportStore.getState().importFiles(files())
    expect(await useWorkspaceImportStore.getState().importFiles(files())).toBe(false)
    finish()
    await first
    expect(apiFetch).toHaveBeenCalledTimes(2)
  })

  it('distinguishes bytes sent from registration and can cancel a queued file', async () => {
    const store = useWorkspaceImportStore.getState
    apiFetch.mockImplementationOnce(async (_url, _init, progress) => {
      progress(2)
      expect(store().transfers[0]).toMatchObject({ status: 'Uploading', loaded: 2, size: 4 })
      const queued = store().transfers[1]
      expect(queued.status).toBe('Queued')
      store().cancel(queued.id)
      progress(4)
      expect(store().transfers[0].status).toBe('Processing')
      return { ok: true, json: async () => ({ file: 'one.pdb' }) }
    })
    expect(await store().importFiles(files())).toBe(false)
    expect(store().transfers.map(t => t.status)).toEqual(['Completed', 'Cancelled'])
    expect(apiFetch).toHaveBeenCalledOnce()
    store().clearFinished()
    expect(store().transfers).toEqual([])
  })

  it('aborts the current request without dropping remaining uploads', async () => {
    const store = useWorkspaceImportStore.getState
    apiFetch.mockImplementationOnce(async (_url, init) => {
      store().cancel(store().transfers[0].id)
      init.signal.throwIfAborted()
    })
    await store().importFiles(files())
    expect(store().transfers.map(t => t.status)).toEqual(['Cancelled', 'Completed'])
    expect(state.reload).toHaveBeenCalledOnce()
  })

  it('retries failed remote imports only in the original workspace', async () => {
    const store = useWorkspaceImportStore.getState
    apiFetch.mockResolvedValueOnce({ ok: false, json: async () => ({ error: 'Unavailable' }) })
    await store().runBatch([{ id: '1UBQ', format: 'cif', assembly: 0 }])
    const item = store().transfers[0]
    expect(item).toMatchObject({ status: 'Failed', error: 'Unavailable', size: undefined })
    state.active = { id: 'project-b', effectiveRole: 'owner' }
    store().retry(item.id)
    expect(apiFetch).toHaveBeenCalledOnce()
    state.active.id = 'project-a'
    store().retry(item.id)
    await vi.waitFor(() => expect(store().transfers[0].status).toBe('Completed'))
    expect(apiFetch.mock.calls[1][0]).toBe('/api/workspaces/project-a/fetch-pdb')
  })
})
