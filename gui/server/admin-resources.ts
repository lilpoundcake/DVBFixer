import fs from 'node:fs'
import path from 'node:path'
import { createHash } from 'node:crypto'
import { Readable } from 'node:stream'
import { pipeline } from 'node:stream/promises'
import { createGzip } from 'node:zlib'
import type { IncomingMessage, ServerResponse } from 'node:http'
import { cancelManagedJob, listManagedJobs } from './managed-jobs'
import { resolveWorkspaceFile, tarHeader, workspaceIdAt, workspaceOrderPath, workspaceRoot, workspacesRoot,
  writeJsonAtomic, type WorkspaceAclEntry } from './workspace-api'
import { acquireWorkspaceManifestLock, acquireWorkspaceRunLock, withWorkspaceDirectoryLock } from './workspace-lock'
import { registerOwnerQuota, storageQuotaSettings, workspaceLogicalBytes, WorkspaceQuotaExceededError } from './storage-quota'

function manifest(dir: string) {
  const file = path.join(dir, 'workspace.json')
  if (!fs.lstatSync(file).isFile()) throw new Error('Missing workspace manifest')
  const { ownerPrincipalId, name } = JSON.parse(fs.readFileSync(file, 'utf8'))
  if (typeof ownerPrincipalId !== 'string' || typeof name !== 'string') throw new Error('Invalid workspace')
  return { owner: ownerPrincipalId, name }
}

function projectDirectories(root: string) {
  return [workspacesRoot(root), path.join(root, '_workspace_trash')].flatMap((base, index) => {
    if (index && !fs.existsSync(base)) return []
    if (!fs.lstatSync(base).isDirectory()) throw new Error('Invalid project directory')
    return fs.readdirSync(base, { withFileTypes: true }).flatMap(entry => {
      if (entry.isSymbolicLink()) throw new Error('Unexpected project link')
      if (!entry.isDirectory()) return []
      const dir = path.join(base, entry.name)
      if (!fs.existsSync(path.join(dir, 'workspace.json'))) return []
      const info = manifest(dir)
      return [{ ...info, dir, id: workspaceIdAt(dir), trashed: index === 1 }]
    })
  })
}

function inventory(root: string, owner?: string, measured?: Map<string, number>) {
  return projectDirectories(root).filter(p => !owner || p.owner === owner).map(({ dir, ...project }) => {
    const trash = { bytes: 0 }
    const bytes = workspaceLogicalBytes(dir, trash)
    measured?.set(path.resolve(dir), bytes)
    return { ...project, bytes, trashBytes: project.trashed ? bytes : trash.bytes }
  })
}

function releaseLocks(locks: (() => void)[]) {
  const failures = []
  for (const release of locks.reverse()) {
    try { release() } catch (error) { failures.push(error) }
  }
  if (failures.length) throw new AggregateError(failures, 'Could not release cleanup locks')
}

/** Call while the account is locked in Deleted. Never accept a client-supplied path. */
export function purgeAccountStorage(root: string, owner: string, removeAccount: boolean) {
  return withWorkspaceDirectoryLock(root, () => {
    const unlock: (() => void)[] = []
    try {
      const projects = projectDirectories(root)
      const owned = projects.filter(p => p.owner === owner)
      const grants = []
      // Acquire every affected lease before touching data, including the independent diagnose lane.
      for (const { id, dir, owner: principal } of projects) {
        const file = path.join(dir, 'workspace.json')
        if (principal !== owner && !removeAccount) continue
        const read = () => JSON.parse(fs.readFileSync(file, 'utf8'))
        const exclude = (entry: WorkspaceAclEntry) => entry.principalId !== owner
        if (principal !== owner && read().acl.every(exclude)) continue
        unlock.push(acquireWorkspaceManifestLock(root, id))
        if (!fs.lstatSync(dir).isDirectory() || workspaceIdAt(dir) !== id || manifest(dir).owner !== principal) {
          throw new Error('Workspace changed')
        }
        if (principal === owner) {
          unlock.push(acquireWorkspaceRunLock(root, id))
          unlock.push(acquireWorkspaceRunLock(root, id, 'diagnose'))
        } else {
          const current = read()
          grants.push({ file, current, acl: current.acl.filter(exclude) })
        }
      }
      // A new account with the same name must not inherit shares, even after trash restoration.
      for (const { file, current, acl } of grants) {
        writeJsonAtomic(file, { ...current, acl, revision: current.revision + 1, updatedAt: new Date().toISOString() })
      }
      for (const { dir } of owned) {
        // Keep ownership discoverable for retry if deleting any payload fails.
        for (const name of fs.readdirSync(dir)) {
          if (name !== 'workspace.json') fs.rmSync(path.join(dir, name), { recursive: true })
        }
        fs.unlinkSync(path.join(dir, 'workspace.json'))
        fs.rmdirSync(dir)
      }
      fs.rmSync(workspaceOrderPath(root, owner), { force: true })
      return { projects: owned.length, shares: grants.length }
    } finally {
      releaseLocks(unlock)
    }
  })
}

const sum = (items: { bytes: number }[]) => items.reduce((total, item) => total + item.bytes, 0)

export function usage(root: string, owner?: string) {
  const projects = inventory(root, owner)
  const used = sum(projects)
  if (owner) return { used, projects, trashBytes: projects.reduce((n, p) => n + p.trashBytes, 0) }
  const disk = fs.statfsSync(root)
  const jobs = projects.filter(p => !p.trashed).flatMap(p => listManagedJobs(root, p.id)
    .map(j => ({ workspace: p.id, project: p.name, id: j.id, command: j.command, status: j.status,
      actor: j.requestedByPrincipalId, created: j.createdAt, started: j.startedAt, finished: j.finishedAt,
      exit: j.exitCode, directory: j.outputDir }))).sort((a, b) => b.created.localeCompare(a.created))
  return { used, projects, jobs, capacity: disk.blocks * disk.bsize, free: disk.bavail * disk.bsize,
    workspaceQuota: storageQuotaSettings().workspaceQuotaBytes }
}

export function installQuotas(root: string, settings: () => Record<string, number>, limit: (owner: string) => number) {
  registerOwnerQuota(workspacesRoot(root), (dir, additional, owner, staged) => {
    const id = owner || manifest(dir).owner
    const { totalQuota, reserve } = settings()
    const measured = new Map<string, number>()
    const projects = inventory(root, totalQuota ? undefined : id, measured)
    function enforce(used: number, max: number) {
      if (used + additional > max || used >= max) {
        throw new WorkspaceQuotaExceededError({ quotaBytes: max, usedBytes: used, additionalBytes: additional,
          projectedBytes: used + additional })
      }
    }
    enforce(sum(projects.filter(p => p.owner === id)), limit(id))
    if (totalQuota) enforce(sum(projects), totalQuota)
    const disk = fs.statfsSync(root)
    enforce(0, Math.max(0, disk.bavail * disk.bsize - reserve + staged))
    return measured.get(path.resolve(dir))
  })
}

// Include only recorded, unchanged inputs and outputs, plus the job's known diagnostics.
async function* debugArchive(root: string, id: string, jobId: string) {
  const job = listManagedJobs(root, id).find(j => j.id === jobId)
  if (!job || job.status === 'running' || job.status === 'queued') throw new Error('Job unavailable')
  const base = `runs/job_${jobId}`
  const files = new Map<string, string>()
  for (const name of ['job.json', 'stdout.log', 'stderr.log', 'diagnostics.tar.gz', 'run-summary.json']) {
    files.set(`${base}/${name}`, '')
  }
  for (const item of [...job.provenance?.resolvedInputs || [], ...job.provenance?.outputs || []]) {
    if (/^[0-9a-f]{64}$/.test(item.sha256)) files.set(item.file, item.sha256)
  }
  const skipped: string[] = []
  for (const [name, expected] of files) {
    if (!name || name.includes('\\') || name.split('/').some(s => !s || s === '..' || s === '.')) continue
    let file: string
    try { file = resolveWorkspaceFile(root, id, name) } catch { skipped.push(name); continue }
    const handle = await fs.promises.open(file, fs.constants.O_RDONLY | fs.constants.O_NOFOLLOW | fs.constants.O_NONBLOCK)
    try {
      const stat = await handle.stat()
      if (!stat.isFile() || stat.nlink !== 1) { skipped.push(name); continue }
      if (expected) {
        const hash = createHash('sha256')
        for await (const chunk of handle.createReadStream({ autoClose: false })) hash.update(chunk)
        if (hash.digest('hex') !== expected) { skipped.push(name); continue }
      }
      yield tarHeader(name, stat.size, stat.mtimeMs)
      let written = 0
      if (stat.size) {
        for await (const chunk of handle.createReadStream({ start: 0, end: stat.size - 1, autoClose: false })) {
          written += chunk.length
          yield chunk
        }
      }
      if (written !== stat.size) throw new Error('File changed during export')
      yield Buffer.alloc((512 - stat.size % 512) % 512)
    } finally { await handle.close() }
  }
  const report = Buffer.from(JSON.stringify({ missingOrChanged: skipped }, null, 2))
  yield tarHeader('export-report.json', report.length, Date.now())
  yield report
  yield Buffer.alloc((512 - report.length % 512) % 512 + 1024)
}

export async function adminResources(root: string, url: URL, req: IncomingMessage, res: ServerResponse,
  send: (body: unknown, status?: number) => void, log: (action: string, target: string) => void) {
  const id = url.searchParams.get('workspace') || ''
  const relative = url.searchParams.get('file') || ''
  const action = url.pathname.slice('/v1/admin/'.length)
  if (action === 'cancel' && req.method === 'POST') {
    const job = url.searchParams.get('job') || ''
    if (!/^[a-f0-9-]{36}$/.test(job)) return send({ error: 'Invalid job' }, 400)
    log('cancel request', `${id}/${job}`)
    return send({ status: cancelManagedJob(root, id, job).status })
  }
  if (req.method !== 'GET' || !['files', 'preview', 'download', 'bundle'].includes(action)) {
    return send({ error: 'Unknown operation' }, 404)
  }
  const base = workspaceRoot(root, id)
  if (!fs.lstatSync(workspacesRoot(root)).isDirectory() || !fs.lstatSync(base).isDirectory() ||
      workspaceIdAt(base) !== id || relative.split('/').some(s => s === '..' || s === '.' || s.includes('\\'))) {
    return send({ error: 'Invalid workspace path' }, 400)
  }
  const file = relative ? resolveWorkspaceFile(root, id, relative) : fs.realpathSync(base)
  if (file !== path.resolve(fs.realpathSync(base), relative)) return send({ error: 'Links are unavailable' }, 403)
  const target = `${id}/${relative}`
  if (action === 'bundle') {
    const job = url.searchParams.get('job') || ''
    if (!/^[a-f0-9-]{36}$/.test(job)) return send({ error: 'Invalid job' }, 400)
    log('download debug archive', `${id}/${job}`)
    res.setHeader('Content-Type', 'application/gzip')
    res.setHeader('Content-Disposition', 'attachment')
    return pipeline(Readable.from(debugArchive(root, id, job)), createGzip(), res)
  }
  if (action === 'files') {
    log('browse', target)
    return send(fs.readdirSync(file, { withFileTypes: true }).flatMap(entry => {
      if (!entry.isDirectory() && !entry.isFile()) return []
      const stat = fs.lstatSync(path.join(file, entry.name))
      return [{ name: entry.name, directory: entry.isDirectory(), bytes: stat.size, modified: stat.mtimeMs }]
    }))
  }
  const fd = fs.openSync(file, fs.constants.O_RDONLY | fs.constants.O_NOFOLLOW | fs.constants.O_NONBLOCK)
  let streaming = false
  try {
    const stat = fs.fstatSync(fd)
    if (!stat.isFile() || stat.nlink !== 1) return send({ error: 'Not a regular file' }, 403)
    log(action, target)
    if (action === 'preview') {
      const buffer = Buffer.alloc(Math.min(stat.size, 131072))
      const n = fs.readSync(fd, buffer, 0, buffer.length, relative.endsWith('.log') ? stat.size - buffer.length : 0)
      return send({ text: buffer.subarray(0, n).toString(), truncated: n < stat.size })
    }
    res.setHeader('Content-Type', 'application/octet-stream')
    res.setHeader('Content-Disposition', 'attachment')
    res.setHeader('X-Content-Type-Options', 'nosniff')
    const stream = fs.createReadStream(file, { fd })
    streaming = true
    res.once('close', () => stream.destroy())
    stream.on('error', () => res.destroy()).pipe(res)
  } finally { if (!streaming) fs.closeSync(fd) }
}
