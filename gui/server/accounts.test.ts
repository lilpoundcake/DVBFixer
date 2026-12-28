import { it, expect } from 'vitest'
import connect from 'connect'
import fs from 'node:fs'
import os from 'node:os'
import path from 'node:path'
import { once } from 'node:events'
import { createHash, randomUUID } from 'node:crypto'
import { gunzipSync } from 'node:zlib'
import { registerApiRoutes } from './api-routes'
import { passwordHash } from './accounts'
import { parseAuthConfig } from './auth'
import { createWorkspace, deleteWorkspace, deleteWorkspaceArtifact, loadWorkspace, workspaceRoot,
  workspaceOrderPath, writeJsonAtomic } from './workspace-api'
import { acquireWorkspaceRunLock } from './workspace-lock'
import { assertWorkspaceQuota } from './storage-quota'

it('migrates users, enforces password sessions and owner quotas, audits read-only support access', async () => {
  const root = fs.mkdtempSync(path.join(os.tmpdir(), 'admin-test-'))
  const config = parseAuthConfig({
    DVBFIXER_SERVER_PROFILE: 'oneq-full', DVBFIXER_BOOTSTRAP_ADMIN_USERNAME: 'root',
    DVBFIXER_AUTH_PRINCIPALS: JSON.stringify({ version: 1, principals: [{ id: 'Alice', tokenSha256: '0'.repeat(64) }] }),
  })
  if (!config.enabled) throw new Error('missing auth')
  const temporary = 'temporary-password'
  const changed = 'a-new-secret-phrase'
  function start(bootstrapHash?: string) {
    const app = connect()
    registerApiRoutes({ middlewares: app }, { projectRoot: process.cwd(), profile: 'oneq-full', dataRoot: root,
      authConfig: { ...config, bootstrapHash }, legacyWorkspaceOwner: 'Alice' })
    return app.listen(0, '127.0.0.1')
  }
  let server = start(await passwordHash(temporary))
  await once(server, 'listening')
  function request(url: string, session: Record<string, string> = {}, data?: object) {
    const address = server.address()
    if (!address || typeof address === 'string') throw new Error('no port')
    return fetch(`http://127.0.0.1:${address.port}/api/${url}`, {
      headers: { 'X-Dvb-Client': 'workspace', ...session }, method: data ? 'POST' : 'GET',
      body: data ? JSON.stringify(data) : undefined,
    })
  }
  async function login(id: string, password: string) {
    const response = await request('account/login', {}, { id, password })
    expect(response.status).toBe(200)
    const set = response.headers.get('set-cookie')!
    expect(set).toContain('Secure; HttpOnly; SameSite=Strict')
    const cookie = set.split(';')[0]
    const { tab } = await (await request('session', { cookie })).json()
    return { cookie, 'X-Dvb-Session': tab }
  }
  async function activate(id: string) {
    const first = await login(id, temporary)
    expect((await request('workspaces', first)).status).toBe(403)
    expect((await request('account/password', first, { old: temporary, password: changed })).status).toBe(200)
    expect((await request('session', first)).status).toBe(401)
    return login(id, changed)
  }
  try {
    const admin = await activate('root')
    const overview = 'v1/admin/overview'
    const report = await (await request(overview, admin)).json()
    expect(report.users[0]).toMatchObject({ id: 'Alice', disabled: true })
    expect(JSON.stringify(report)).not.toContain('argon2')
    const alice = { id: 'Alice', disabled: false, admin: false, password: temporary, quota: 10000,
      create: false, expires: 0, name: '', email: '' }
    expect((await request('v1/admin/users', admin, alice)).status).toBe(200)
    const user = await activate('Alice')
    const second = await login('Alice', changed)
    expect((await (await request('session', second)).json()).principal.reset).toBe(false)
    expect((await request('account/profile', user, { name: 'Alice', email: '', admin: true })).status).toBe(400)
    const profile = { name: 'Alice Smith', email: 'alice@example.org' }
    expect((await request('account/profile', user, profile)).status).toBe(200)
    expect((await (await request('session', user)).json()).principal).toMatchObject({ ...profile, admin: false })
    expect((await request('account/revoke-others', user, {})).status).toBe(200)
    expect((await request('session', second)).status).toBe(401)
    expect((await (await request('account', user)).json()).sessions).toMatchObject([{ isCurrent: 1 }])
    expect((await request('v1/admin/users', admin, { ...alice, ...profile, password: undefined, quota: 10001 })).status).toBe(200)
    expect((await (await request('session', user)).json()).principal.reset).toBe(false)
    expect((await request(overview, user)).status).toBe(403)
    expect((await request(overview, { ...admin, cookie: user.cookie })).status).toBe(401)
    expect((await request('v1/admin/users', admin, { ...alice, id: 'root' })).status).toBe(400)
    const create = async (name: string) => {
      const response = await request('workspaces', user, { name })
      expect(response.status).toBe(201)
      return (await response.json()).id
    }
    const w = await create('First')
    const other = await create('Second')
    for (const name of ['attachment.bin', 'README', '_notes.tsv', 'photo.svg', 'archive.zip', 'stdout.log']) {
      const upload = await request(`workspaces/${w}/import`, { ...user, 'X-File-Name': name }, { example: true })
      expect(upload.status).toBe(201)
      const artifact = await upload.json()
      expect(artifact).toMatchObject({ kind: 'artifact', hidden: false })
      const url = `workspaces/${w}/files/${artifact.file}`
      const read = await request(url, user)
      if (name !== 'stdout.log') expect(read.headers.get('content-disposition')).toContain('attachment')
      expect(await read.json()).toEqual({ example: true })
      expect((await request(url, admin)).status).toBe(404)
    }
    for (const name of ['..', 'workspace.json', 'homology-project.json']) {
      expect((await request(`workspaces/${w}/import`, { ...user, 'X-File-Name': name }, {})).status).toBe(400)
    }
    const dir = workspaceRoot(root, w)
    const bin = async () => (await request('account/trash', user)).json()
    const original = loadWorkspace(root, w).artifacts[0]
    deleteWorkspaceArtifact(root, w, original.id, 'Alice')
    const deleted = await bin()
    expect(deleted).toMatchObject({ days: 7, items: [{ name: original.file, project: false }] })
    expect((await request('v1/admin/trash?owner=Alice', user)).status).toBe(403)
    expect((await (await request('account/trash?owner=Alice', admin)).json()).items).toEqual([])
    const restore = { action: 'restore', key: deleted.items[0].key, snapshot: deleted.snapshot }
    expect((await request('account/trash', user, restore)).status).toBe(200)
    expect(loadWorkspace(root, w).artifacts).toContainEqual(original)
    expect(fs.readFileSync(path.join(dir, original.file), 'utf8')).toBe('{"example":true}')
    const changeQuota = (quota: number) => request('v1/admin/users', admin, {
      ...alice, ...profile, password: undefined, quota,
    })
    expect((await changeQuota(1)).status).toBe(200)
    expect(() => assertWorkspaceQuota(dir, 1)).toThrow(/quota/)
    deleteWorkspaceArtifact(root, w, original.id, 'Alice')
    expect((await request('account/trash', user, { action: 'empty', snapshot: deleted.snapshot })).status).toBe(400)
    const before = (await (await request('account', user)).json()).used
    const currentBin = await bin()
    expect((await request('v1/admin/trash?owner=Alice', admin, {
      action: 'purge', key: currentBin.items[0].key, snapshot: currentBin.snapshot,
    })).status).toBe(200)
    expect((await (await request('account', user)).json()).used).toBe(before - currentBin.items[0].bytes)
    expect((await changeQuota(10001)).status).toBe(200)
    deleteWorkspace(root, other, 'Alice')
    const project = await bin()
    expect(project.items[0].project).toBe(true)
    expect((await request('account/trash', user, { action: 'restore', key: project.items[0].key,
      snapshot: project.snapshot })).status).toBe(200)
    expect(loadWorkspace(root, other).name).toBe('Second')
    expect((await bin()).items).toEqual([])
    fs.writeFileSync(path.join(dir, 'files', 'debug.txt'), 'hello')
    expect(() => assertWorkspaceQuota(workspaceRoot(root, other), 9999)).toThrow(/quota/)
    const preview = `v1/admin/preview?workspace=${w}&file=`
    expect((await request(preview + 'files/debug.txt', user)).status).toBe(403)
    expect(await (await request(preview + 'files/debug.txt', admin)).json()).toMatchObject({ text: 'hello' })
    expect((await request(preview + '../../_admin/accounts.sqlite', admin)).ok).toBe(false)
    expect(await (await request('v1/admin/audit', admin)).text()).toContain('files/debug.txt')
    const job = randomUUID()
    const run = path.join(dir, 'runs', `job_${job}`)
    fs.mkdirSync(run)
    fs.writeFileSync(path.join(run, 'stdout.log'), 'tool output')
    fs.writeFileSync(path.join(run, 'job.json'), JSON.stringify({
      id: job, status: 'failed', workspaceId: w, createdAt: new Date().toISOString(),
      provenance: { resolvedInputs: [{ file: 'files/debug.txt', sha256: createHash('sha256').update('hello').digest('hex') }] },
    }))
    const bundle = `v1/admin/bundle?workspace=${w}&job=${job}`
    const archive = async () => {
      const response = await request(bundle, admin)
      expect(response.status).toBe(200)
      return gunzipSync(Buffer.from(await response.arrayBuffer())).toString()
    }
    expect(await archive()).toContain('hello')
    fs.writeFileSync(path.join(dir, 'files', 'debug.txt'), 'replacement')
    const updated = await archive()
    expect(updated).toContain('tool output')
    expect(updated).not.toContain('replacement')
    expect(updated).not.toContain('accounts.sqlite')
    const remove = { id: 'Alice', action: 'delete', confirm: 'Alice' }
    expect((await request('v1/admin/users', user, remove)).status).toBe(403)
    expect((await request('v1/admin/users', admin, { ...remove, id: 'root', confirm: 'root' })).status).toBe(400)
    expect((await request('v1/admin/users', admin, { ...remove, confirm: 'alice' })).status).toBe(400)
    expect((await request('v1/admin/users', admin, remove)).status).toBe(200)
    expect((await request('session', user)).status).toBe(401)
    expect((await request('v1/admin/users', admin, { ...alice, create: true })).status).toBe(400)
    expect((await request('v1/admin/users', admin, alice)).status).toBe(400)
    expect(fs.readFileSync(path.join(dir, 'files', 'debug.txt'), 'utf8')).toBe('replacement')
    server.close()
    server = start()
    await once(server, 'listening')
    expect((await request(overview, await login('root', changed))).status).toBe(200)
    expect((await request('account/login', {}, { id: 'Alice', password: changed })).status).toBe(401)
    const operator = await login('root', changed)
    expect((await request('v1/admin/users', operator, { ...remove, action: 'restore' })).status).toBe(200)
    expect((await request('account/login', {}, { id: 'Alice', password: changed })).status).toBe(401)
    expect((await request('v1/admin/users', operator, alice)).status).toBe(200)
    const restored = await activate('Alice')
    expect((await request(`workspaces/${w}`, restored)).status).toBe(200)
    expect((await request('v1/admin/users', operator, { ...alice, password: '', disabled: true })).status).toBe(200)
    expect((await request('session', restored)).status).toBe(401)

    const manage = async (data: object) => (await request('v1/admin/users', operator, data)).status
    const snapshot = async () => (await request(overview, operator)).json()
    const deletion = async (id: string) => (await snapshot()).users.find((u: { id: string }) => u.id === id)?.deletedAt
    expect(await manage(remove)).toBe(200)
    const deletedAt = await deletion('Alice')
    expect(await manage({ ...remove, action: 'purgeUser', deletedAt })).toBe(400) // required at startup
    deleteWorkspace(root, other, 'Alice')
    const clear = { ...remove, action: 'purgeFiles', deletedAt }
    expect(await manage({ ...clear, confirm: 'alice' })).toBe(400)
    expect(await manage({ ...clear, deletedAt: deletedAt - 1 })).toBe(400)
    for (const lane of [undefined, 'diagnose'] as const) {
      const release = acquireWorkspaceRunLock(root, other, lane)
      try { expect(await manage(clear)).toBe(409) } finally { release() }
      expect(fs.existsSync(dir)).toBe(true)
    }
    expect(await manage(clear)).toBe(200)
    expect(fs.existsSync(dir)).toBe(false)
    expect(fs.readdirSync(path.join(root, '_workspace_trash'))).toEqual([])
    expect((await snapshot()).used).toBe(0)
    expect(await deletion('Alice')).toBe(deletedAt)

    const bob = { ...alice, id: 'Bob', disabled: true, password: '', create: true }
    expect(await manage(bob)).toBe(200)
    const purge = { id: 'Bob', confirm: 'Bob', action: 'purgeUser' }
    expect(await manage({ ...purge, deletedAt: 0 })).toBe(400)
    const owned = createWorkspace(root, 'Owned', 'Bob')
    const folder = workspaceRoot(root, owned.id)
    const shared = createWorkspace(root, 'Shared', 'root')
    const sharedDir = workspaceRoot(root, shared.id)
    const acl = [{ principalId: 'Bob', role: 'writer' }, { principalId: 'Alice', role: 'reader' }]
    writeJsonAtomic(path.join(sharedDir, 'workspace.json'), { ...shared, acl })
    const archived = createWorkspace(root, 'Archived', 'root')
    writeJsonAtomic(path.join(workspaceRoot(root, archived.id), 'workspace.json'), { ...archived, acl })
    deleteWorkspace(root, archived.id, 'root')
    writeJsonAtomic(workspaceOrderPath(root, 'Bob'), [owned.id])
    expect(await manage({ ...purge, action: 'delete' })).toBe(200)
    const bobDeletedAt = await deletion('Bob')
    fs.symlinkSync(sharedDir, path.join(folder, 'external'))
    expect(await manage({ ...purge, deletedAt: bobDeletedAt })).toBe(200)
    expect(await deletion('Bob')).toBeUndefined()
    expect(fs.existsSync(folder)).toBe(false)
    expect(fs.existsSync(workspaceOrderPath(root, 'Bob'))).toBe(false)
    expect(loadWorkspace(root, shared.id).acl).toEqual([acl[1]])
    const trash = path.join(root, '_workspace_trash')
    expect(JSON.parse(fs.readFileSync(path.join(trash, fs.readdirSync(trash)[0], 'workspace.json'), 'utf8')).acl).toEqual([acl[1]])
    expect(await manage(bob)).toBe(200)
    const events = await (await request('v1/admin/audit', operator)).text()
    expect(events).toContain('purge files')
    expect(events).toContain('purge user')
  } finally {
    server.close()
    fs.rmSync(root, { force: true, recursive: true })
  }
}, 15000) // Multiple real password hashes, HTTP sessions and durable filesystem operations.
