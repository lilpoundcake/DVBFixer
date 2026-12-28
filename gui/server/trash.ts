import fs from 'node:fs'
import path from 'node:path'
import { createHash } from 'node:crypto'
import { restoreTrashEntry, workspaceIdAt, workspacesRoot } from './workspace-api'
import { acquireWorkspaceRunLock, withWorkspaceManifestLock } from './workspace-lock'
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

export function changeTrash(root: string, item: Entry, action: 'restore' | 'purge' | 'expire', audit: Audit) {
  withWorkspaceManifestLock(root, item.id, () => {
    const { workspace, file, id, owner, project } = item
    if (!fs.lstatSync(workspace).isDirectory() || workspaceIdAt(workspace) !== id ||
        JSON.parse(fs.readFileSync(path.join(workspace, 'workspace.json'), 'utf8')).ownerPrincipalId !== owner ||
        (!project && !fs.lstatSync(path.dirname(file)).isDirectory()) || fs.lstatSync(file).isSymbolicLink()) {
      throw new Error('Trash changed')
    }
    if (action === 'restore') restoreTrashEntry(root, id, file, project)
    else {
      const release = acquireWorkspaceRunLock(root, id)
      try {
        const diagnose = acquireWorkspaceRunLock(root, id, 'diagnose')
        try { fs.rmSync(file, { recursive: true }) } finally { diagnose() }
      } finally { release() }
    }
    audit(`${action} trash`, JSON.stringify({ owner, id, project, key: item.key, name: item.name }))
  })
}
