import fs from 'node:fs'
import path from 'node:path'
import { createHash } from 'node:crypto'
import { restoreTrashEntry, workspaceIdAt, workspacesRoot } from './workspace-api'
import { acquireWorkspaceRunLock, withWorkspaceManifestLock, WorkspaceManifestLockError, WorkspaceRunLockError } from './workspace-lock'
import { workspaceLogicalBytes } from './storage-quota'

const day = 86400000
type Policy = { trashDays: number; trashSince: number }
type Audit = (action: string, target: string) => void
type Entry = { key: string; file: string; workspace: string; owner: string; id: string; project: boolean
  name: string; workspaceName: string; deleted: number; expires: number; bytes: number }
const identity = (parts: string[]) => createHash('sha256').update(JSON.stringify(parts)).digest('hex')

function directories(base: string) {
  const stat = fs.lstatSync(base, { throwIfNoEntry: false })
  if (!stat) return []
  if (!stat.isDirectory()) throw new Error('Invalid trash root')
  return fs.readdirSync(base, { withFileTypes: true })
}

/** Only server-created entries can be selected. Never resolve a client-provided path. */
export function trashEntries(root: string, policy: Policy, owner?: string, expiredOnly = false) {
  const entries: Entry[] = []
  for (const project of [false, true]) {
    const base = project ? path.join(root, '_workspace_trash') : workspacesRoot(root)
    for (const dir of directories(base)) {
      if (!dir.isDirectory()) continue
      const workspace = path.join(base, dir.name)
      const bin = path.join(workspace, '.trash')
      if (!project && !fs.existsSync(bin)) continue
      const manifest = path.join(workspace, 'workspace.json')
      if (!fs.lstatSync(manifest, { throwIfNoEntry: false })?.isFile()) continue
      const { name, ownerPrincipalId: user } = JSON.parse(fs.readFileSync(manifest, 'utf8'))
      if (!user || (owner !== undefined && owner !== user)) continue
      const id = workspaceIdAt(workspace)
      const add = (file: string, label: string, deleted: number) => {
        const expires = policy.trashDays ? Math.max(deleted, policy.trashSince) + policy.trashDays * day : 0
        if (!Number.isFinite(deleted) || (expiredOnly && (!expires || expires > Date.now()))) return
        const key = identity([user, id, project ? 'project' : 'file', path.basename(file)])
        const stat = fs.lstatSync(file)
        const bytes = expiredOnly ? 0 : stat.isFile() ? stat.size : workspaceLogicalBytes(file)
        entries.push({ key, file, workspace, owner: user as string, id, project, name: label,
          workspaceName: name as string, deleted, expires, bytes })
      }
      if (project) {
        const marker = path.join(root, '.workspace-deletions', `${id}.json`)
        if (!fs.lstatSync(marker, { throwIfNoEntry: false })?.isFile()) continue
        const record = JSON.parse(fs.readFileSync(marker, 'utf8'))
        if (record.workspaceId === id && record.trashName === dir.name) add(workspace, name, Date.parse(record.deletedAt))
        continue
      }
      for (const item of directories(bin)) {
        const match = /^(\d{13})-[a-f0-9]{8}(?:-[a-f0-9]{4}){3}-[a-f0-9]{12}(?:-(.+))?$/.exec(item.name)
        if (!match) continue
        const file = path.join(bin, item.name)
        if (item.isFile() && match[2]) add(file, match[2], Number(match[1]))
        if (item.isDirectory() && !match[2]) {
          const meta = path.join(file, 'artifact.json')
          if (!fs.lstatSync(meta, { throwIfNoEntry: false })?.isFile() ||
              !fs.lstatSync(path.join(file, 'payload'), { throwIfNoEntry: false })?.isFile()) continue
          add(file, JSON.parse(fs.readFileSync(meta, 'utf8')).file, Number(match[1]))
        }
      }
    }
  }
  return entries
}

export function trashView(entries: Entry[]) {
  return {
    snapshot: identity(entries.map(e => e.key).sort()),
    items: entries.map(({ key, project, name, workspaceName, bytes, deleted, expires }) =>
      ({ key, project, name, workspaceName, bytes, deleted, expires })),
  }
}

/** Only act on a fresh, owner-scoped inventory matching the confirmed dialog. */
export function applyTrashAction(root: string, entries: Entry[], body: unknown, audit: Audit) {
  if (!body || typeof body !== 'object') return { status: 400, body: { error: 'Invalid trash request' } }
  const { action, key, snapshot } = body as Record<string, unknown>
  if (action !== 'restore' && action !== 'purge' && action !== 'empty') {
    return { status: 400, body: { error: 'Invalid trash action' } }
  }
  const selected = action === 'empty' ? entries : entries.filter(e => e.key === key)
  if (!selected.length || snapshot !== trashView(entries).snapshot) {
    return { status: 400, body: { error: 'Trash has changed. Refresh first.' } }
  }
  try {
    if (action === 'empty') {
      const busy = emptyTrash(root, selected, audit)
      if (busy) return { status: 409, body: { error: `Deleted ${selected.length - busy} of ${selected.length}. Busy workspaces: ${busy} items remain. Retry when jobs finish.` } }
    } else changeTrash(root, selected[0], action, audit)
  } catch {
    return { status: 409, body: { error: 'Could not finish. Check for active jobs, quota limits or conflicting filenames, then refresh.' } }
  }
  return { status: 200, body: { ok: true } }
}

export function changeTrash(root: string, item: Entry, action: 'restore' | 'purge' | 'expire', audit: Audit) {
  changeGroup(root, [item], action, audit)
}

/** Reuse the locks for a whole workspace. A running job only blocks its own group. */
export function emptyTrash(root: string, entries: Entry[], audit: Audit) {
  const groups = new Map<string, Entry[]>()
  for (const entry of entries) {
    const group = groups.get(entry.workspace) ?? []
    group.push(entry)
    groups.set(entry.workspace, group)
  }
  let busy = 0
  for (const group of groups.values()) {
    try { changeGroup(root, group, 'purge', audit) }
    catch (error) {
      if (!(error instanceof WorkspaceRunLockError || error instanceof WorkspaceManifestLockError)) throw error
      busy += group.length
    }
  }
  return busy
}

function changeGroup(root: string, items: Entry[], action: 'restore' | 'purge' | 'expire', audit: Audit) {
  const item = items[0]
  withWorkspaceManifestLock(root, item.id, () => {
    const { workspace, id, owner, project } = item
    if (!fs.lstatSync(workspace).isDirectory() || workspaceIdAt(workspace) !== id ||
        JSON.parse(fs.readFileSync(path.join(workspace, 'workspace.json'), 'utf8')).ownerPrincipalId !== owner ||
        (!project && !fs.lstatSync(path.dirname(item.file)).isDirectory()) ||
        items.some(e => e.id !== id || e.owner !== owner || e.project !== project || fs.lstatSync(e.file).isSymbolicLink())) {
      throw new Error('Trash changed')
    }
    const record = (e: Entry) => audit(`${action} trash`, JSON.stringify({ owner, id, project, key: e.key, name: e.name }))
    if (action === 'restore') {
      restoreTrashEntry(root, id, item.file, project)
      record(item)
    }
    else {
      const release = acquireWorkspaceRunLock(root, id)
      try {
        const diagnose = acquireWorkspaceRunLock(root, id, 'diagnose')
        try {
          for (const entry of items) {
            fs.rmSync(entry.file, { recursive: true })
            record(entry)
          }
        } finally { diagnose() }
      } finally { release() }
    }
  })
}
