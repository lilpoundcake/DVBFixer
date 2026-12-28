import { createHash, randomBytes } from 'node:crypto'
import { createRequire } from 'node:module'
import type { DatabaseSync } from 'node:sqlite'
import fs from 'node:fs'
import path from 'node:path'
import { argon2id, argon2Verify } from 'hash-wasm'
import { attachAccount, PRINCIPAL_ID_PATTERN, type AuthConfig } from './auth'
import { ensureRequestId, routeLabel } from './request-observability'
import type { ApiMiddleware } from './http-types'
import { readRequestBody, errorStatus } from './request-body'
import { adminResources, installQuotas, purgeAccountStorage, usage } from './admin-resources'
import { applyTrashAction, changeTrash, trashEntries, trashView } from './trash'

const day = 86400000
const cookie = '__Host-dvbfixer'
const digest = (value: string) => createHash('sha256').update(value).digest('hex')
export class AccountError extends Error {
  statusCode: number
  constructor(status: number, message: string) {
    super(message)
    this.statusCode = status
  }
}

function check(condition: unknown, message = 'Invalid account settings'): asserts condition {
  if (!condition) throw new AccountError(400, message)
}

export async function passwordHash(password: string) {
  check(typeof password === 'string' && password.length >= 12 && password.length <= 256,
    'Use a password of 12–256 characters')
  return argon2id({ password, salt: randomBytes(16), iterations: 3, parallelism: 1,
    memorySize: 19456, hashLength: 32, outputType: 'encoded' })
}

function transaction(db: DatabaseSync, run: () => void) {
  db.exec('BEGIN IMMEDIATE')
  try { run(); db.exec('COMMIT') }
  catch (error) { db.exec('ROLLBACK'); throw error }
}

type Account = {
  deletedAt: number
  id: string; hash: string | null; admin: number; disabled: number; reset: number
  quota: number | null; locked: number; last: number; expires: number; name: string; email: string
}
type Session = Account & { sid: string; until: number }
const visible = (u: Account) => ({
  deletedAt: u.deletedAt,
  id: u.id, admin: !!u.admin, disabled: !!u.disabled, reset: !!u.reset, quota: u.quota,
  last: u.last, expires: u.expires, name: u.name, email: u.email, locked: u.locked,
})
const validBytes = (n: unknown) => Number.isSafeInteger(n) && Number(n) >= 0

export function accountMiddleware(root: string, config: Extract<AuthConfig, { enabled: true }>,
  legacyOwner: string, version: string, retention: number): ApiMiddleware {
  const dir = path.join(root, '_admin')
  fs.mkdirSync(dir, { recursive: true, mode: 0o700 })
  if (!fs.lstatSync(dir).isDirectory()) throw new Error('Invalid admin directory')
  fs.chmodSync(dir, 0o700)
  const file = path.join(dir, 'accounts.sqlite')
  if (fs.lstatSync(file, { throwIfNoEntry: false })?.isSymbolicLink()) throw new Error('Invalid account database')
  const sqlite = createRequire(import.meta.url)('node:sqlite') as typeof import('node:sqlite')
  const db = new sqlite.DatabaseSync(file)
  db.exec(`PRAGMA busy_timeout=3000;
    CREATE TABLE IF NOT EXISTS users(id TEXT PRIMARY KEY, hash TEXT, admin INTEGER DEFAULT 0,
      disabled INTEGER DEFAULT 0, reset INTEGER DEFAULT 1, quota INTEGER, attempts INTEGER DEFAULT 0,
      locked INTEGER DEFAULT 0, last INTEGER DEFAULT 0, expires INTEGER DEFAULT 0,
      name TEXT DEFAULT '', email TEXT DEFAULT '');
    CREATE TABLE IF NOT EXISTS sessions(sid TEXT PRIMARY KEY, id TEXT, until INTEGER, created INTEGER);
    CREATE TABLE IF NOT EXISTS events(time INTEGER, actor TEXT, action TEXT, target TEXT);
    CREATE TABLE IF NOT EXISTS access(time INTEGER, actor TEXT, method TEXT, route TEXT, status INTEGER, request TEXT);
    CREATE INDEX IF NOT EXISTS access_time ON access(time);
    CREATE INDEX IF NOT EXISTS event_time ON events(time);
    CREATE TABLE IF NOT EXISTS settings(defaultQuota INTEGER, totalQuota INTEGER, reserve INTEGER);
    INSERT INTO settings(defaultQuota,totalQuota,reserve) SELECT 5368709120,0,67108864 WHERE NOT EXISTS (SELECT 1 FROM settings);`)
  const user = (id: string) => db.prepare('SELECT * FROM users WHERE id=?').get(id) as Account | undefined
  const audit = (actor: string, action: string, target = '') => {
    db.prepare('INSERT INTO events VALUES(?,?,?,?)').run(Date.now(), actor, action, target)
  }
  transaction(db, () => {
    if (!db.prepare("SELECT 1 FROM pragma_table_info('settings') WHERE name='trashDays'").get()) {
      db.exec('ALTER TABLE settings ADD COLUMN trashDays INTEGER NOT NULL DEFAULT 7')
      db.exec('ALTER TABLE settings ADD COLUMN trashSince INTEGER NOT NULL DEFAULT 0')
      db.prepare('UPDATE settings SET trashSince=?').run(Date.now())
    }
    if (!db.prepare("SELECT 1 FROM pragma_table_info('users') WHERE name='deletedAt'").get()) {
      db.exec('ALTER TABLE users ADD COLUMN deletedAt INTEGER NOT NULL DEFAULT 0')
    }
    if (db.prepare('SELECT 1 FROM users LIMIT 1').get()) return
    if (!config.bootstrapHash || !config.bootstrapAdmin) throw new Error('First start requires DVBFIXER_BOOTSTRAP_ADMIN_PASSWORD')
    db.prepare('INSERT INTO users(id,hash,admin) VALUES(?,?,1)').run(config.bootstrapAdmin, config.bootstrapHash)
    for (const id of [legacyOwner, ...config.principals.map(p => p.id)]) {
      db.prepare('INSERT OR IGNORE INTO users(id,disabled) VALUES(?,1)').run(id)
    }
    audit(config.bootstrapAdmin, 'bootstrap')
  })
  if (!user(legacyOwner)) throw new Error('Unknown legacy owner')
  const settings = () => db.prepare('SELECT * FROM settings').get() as Record<string, number> & { trashDays: number; trashSince: number }
  // Give existing trash a full retention window after migration. Skip busy jobs and retry later.
  setInterval(() => {
    try {
      const policy = settings()
      if (!policy.trashDays) return
      for (const item of trashEntries(root, policy, undefined, true)) {
        try { changeTrash(root, item, 'expire', (action, target) => audit('system', action, target)) }
        catch { console.warn('Trash cleanup deferred for', item.key) }
      }
    } catch { console.warn('Trash cleanup unavailable') }
  }, 3600000).unref()
  installQuotas(root, settings, id => user(id)?.quota ?? settings().defaultQuota)
  const revoke = (id: string) => db.prepare('DELETE FROM sessions WHERE id=?').run(id)
  let pruneAt = 0
  let hashing = 0
  const pending = new Set<string>()
  async function limited<T>(key: string, fn: () => Promise<T>) {
    if (hashing >= 3 || pending.has(key)) throw new AccountError(429, 'Please retry shortly')
    pending.add(key)
    hashing++
    try { return await fn() } finally { hashing--; pending.delete(key) }
  }
  return async (req, res, next) => {
    const url = new URL(`http://localhost/${(req.url || '').replace(/^\//, '')}`)
    const route = url.pathname
    const get = req.method === 'GET'
    if (get && (req.url === '/health' || req.url === '/v1/openapi.json')) return next()
    const requestId = ensureRequestId(req, res)
    let actor = ''
    res.once('finish', () => {
      try {
        db.prepare('INSERT INTO access VALUES(?,?,?,?,?,?)')
          .run(Date.now(), actor, req.method || '', routeLabel(route), res.statusCode, requestId)
      } catch { console.error('Cannot record account access') }
    })
    res.setHeader('Cache-Control', 'no-store')
    const send = (body: unknown, status = 200) => {
      res.statusCode = status
      res.setHeader('Content-Type', 'application/json')
      res.end(JSON.stringify(body))
    }
    try {
      // This header is never allowed in cross-origin preflights. Bind each tab to its original session.
      if (req.headers['x-dvb-client'] !== 'workspace' ||
          (req.headers['sec-fetch-site'] && req.headers['sec-fetch-site'] !== 'same-origin')) {
        return send({ error: 'Same-origin client required' }, 403)
      }
      if (Date.now() >= pruneAt) {
        db.prepare('DELETE FROM sessions WHERE until<=?').run(Date.now())
        db.prepare('DELETE FROM events WHERE time<?').run(Date.now() - retention * day)
        db.prepare('DELETE FROM access WHERE time<?').run(Date.now() - retention * day)
        pruneAt = Date.now() + 3600000
      }
      const post = req.method === 'POST'
      const body = async () => {
        const raw = await readRequestBody(req, 8192)
        try {
          const value = JSON.parse(raw.toString())
          if (value && typeof value === 'object' && !Array.isArray(value)) return value
        } catch { /* reject below */ }
        throw new AccountError(400, 'Invalid JSON')
      }
      const setCookie = (key: string, seconds?: number) => res.setHeader('Set-Cookie',
        `${cookie}=${key}; Path=/; Secure; HttpOnly; SameSite=Strict${seconds === undefined ? '' : `; Max-Age=${seconds}`}`)
      if (post && route === '/account/login') {
        const { id, password, remember } = await body()
        check(typeof id === 'string' && PRINCIPAL_ID_PATTERN.test(id) && typeof password === 'string' && password.length <= 256)
        const u = user(id)
        const hash = u?.hash || (db.prepare('SELECT hash FROM users WHERE admin=1 AND hash IS NOT NULL LIMIT 1').get()!.hash as string)
        const valid = await limited(id, () => argon2Verify({ password, hash }))
        if (!u || !valid || u.disabled || u.locked > Date.now() || (u.expires && u.expires <= Date.now()) ||
            !u.hash || user(id)?.hash !== hash || user(id)?.disabled) {
          if (u && !u.disabled && u.locked <= Date.now()) {
            db.prepare(`UPDATE users SET locked=CASE WHEN attempts>=4 THEN ? ELSE 0 END,
              attempts=(attempts+1)%5 WHERE id=?`).run(Date.now() + 900000, id)
          }
          audit(id, 'login failed')
          return send({ error: 'Invalid credentials or account unavailable' }, 401)
        }
        const key = randomBytes(32).toString('base64url')
        const ttl = remember === true ? day * 30 : day
        transaction(db, () => {
          db.prepare('UPDATE users SET attempts=0,locked=0,last=? WHERE id=?').run(Date.now(), id)
          db.prepare('INSERT INTO sessions VALUES(?,?,?,?)').run(digest(key), id, Date.now() + ttl, Date.now())
          audit(id, 'login')
        })
        setCookie(key, remember ? ttl / 1000 : undefined)
        return send({ ok: true })
      }
      const key = req.headers.cookie?.split(/;\s*/).find(c => c.startsWith(`${cookie}=`))?.slice(cookie.length + 1)
      const current = () => db.prepare(`SELECT * FROM sessions JOIN users USING(id)
        WHERE sid=? AND until>? AND disabled=0 AND (expires=0 OR expires>?)`)
        .get(digest(key || ''), Date.now(), Date.now()) as Session | undefined
      const u = current()
      if (!u) return send({ error: 'Sign in required' }, 401)
      attachAccount(req, u.id)
      actor = u.id
      const tab = digest(u.sid)
      if (get && route === '/session') return send({ principal: visible(u), tab })
      if (req.headers['x-dvb-session'] !== tab) return send({ error: 'Session changed' }, 401)
      if (post && route === '/account/logout') {
        db.prepare('DELETE FROM sessions WHERE sid=?').run(u.sid)
        setCookie('', 0)
        audit(u.id, 'logout')
        return send({ ok: true })
      }
      if (post && route === '/account/password') {
        const { old, password } = await body()
        check(typeof old === 'string' && old.length <= 256 && old !== password, 'Choose a different password')
        const hash = await limited(u.id, async () => {
          check(await argon2Verify({ password: old, hash: u.hash! }), 'Incorrect current password')
          return passwordHash(password)
        })
        check(current(), 'Session expired')
        transaction(db, () => {
          db.prepare('UPDATE users SET hash=?,reset=0 WHERE id=?').run(hash, u.id)
          revoke(u.id)
          audit(u.id, 'password changed')
        })
        setCookie('', 0)
        return send({ ok: true })
      }
      if (u.reset) return send({ error: 'Password change required' }, 403)
      if ((get || post) && (route === '/account/trash' || route === '/v1/admin/trash')) {
        const admin = route.startsWith('/v1/admin/')
        if (admin && !u.admin) return send({ error: 'Administrator required' }, 403)
        const owner = admin ? url.searchParams.get('owner') : u.id
        check(owner && PRINCIPAL_ID_PATTERN.test(owner))
        const data = post ? await body() : null
        const latest = current()
        check(latest && !latest.reset && (!admin || latest.admin))
        const policy = settings()
        const entries = trashEntries(root, policy, owner)
        if (get) return send({ ...trashView(entries), days: policy.trashDays })
        const result = applyTrashAction(root, entries, data, (action, target) => audit(u.id, action, target))
        return send(result.body, result.status)
      }
      if (get && route === '/account') {
        const sessions = db.prepare(`SELECT created, until, sid=? AS isCurrent FROM sessions
          WHERE id=? AND until>? ORDER BY isCurrent DESC, created DESC`).all(u.sid, u.id, Date.now())
        return send({ sessions, quota: u.quota ?? settings().defaultQuota, ...usage(root, u.id) })
      }
      if (post && route === '/account/profile') {
        const data = await body()
        check(Object.keys(data).every(key => key === 'name' || key === 'email') &&
          typeof data.name === 'string' && data.name.length <= 128 &&
          typeof data.email === 'string' && data.email.length <= 254, 'Invalid profile fields')
        const name = data.name.trim()
        const email = data.email.trim()
        check(!email || /^[^\s@]+@[^\s@]+$/.test(email), 'Enter a valid email address')
        transaction(db, () => {
          const latest = current()
          check(latest && !latest.reset && latest.name === u.name && latest.email === u.email,
            'Account changed. Reload this page.')
          db.prepare('UPDATE users SET name=?,email=? WHERE id=?').run(name, email, u.id)
          audit(u.id, 'profile updated')
        })
        return send({ name, email })
      }
      if (post && route === '/account/revoke-others') {
        transaction(db, () => {
          db.prepare('DELETE FROM sessions WHERE id=? AND sid<>?').run(u.id, u.sid)
          audit(u.id, 'other sessions revoked')
        })
        return send({ ok: true })
      }
      if (post && route === '/account/revoke') {
        revoke(u.id)
        audit(u.id, 'sessions revoked')
        return send({ ok: true })
      }
      if (!route.startsWith('/v1/admin/')) return next()
      if (!u.admin) return send({ error: 'Administrator required' }, 403)
      const log = (action: string, target: string) => audit(u.id, action, target)
      if (get && route === '/v1/admin/overview') {
        const users = db.prepare('SELECT * FROM users ORDER BY id').all().map(row => visible(row as Account))
        return send({ users, viewer: u.id, legacyOwner, settings: settings(), version, now: Date.now(), ...usage(root) })
      }
      if (get && route === '/v1/admin/audit') {
        return send(db.prepare('SELECT * FROM events ORDER BY time DESC LIMIT 500').all())
      }
      if (get && route === '/v1/admin/logs') {
        return send(db.prepare('SELECT * FROM access ORDER BY time DESC LIMIT 500').all())
      }
      if (post && ['/v1/admin/users', '/v1/admin/settings'].includes(route)) {
        const data = await body()
        check(current()?.admin)
        if (route.endsWith('/settings')) {
          const { defaultQuota, totalQuota, reserve } = data
          const trashDays = data.trashDays ?? settings().trashDays
          check(Number.isInteger(trashDays) && trashDays >= 0 && trashDays <= 3650)
          check([defaultQuota, totalQuota, reserve].every(validBytes) && defaultQuota > 0)
          transaction(db, () => {
            log('storage settings', JSON.stringify({ before: settings(), defaultQuota, totalQuota, reserve, trashDays }))
            db.prepare('UPDATE settings SET defaultQuota=?, totalQuota=?, reserve=?, trashDays=?').run(defaultQuota, totalQuota, reserve, trashDays)
          })
          return send({ ok: true })
        }
        const { id, password, quota, admin, disabled, expires, name, email, create } = data
        check(typeof id === 'string' && PRINCIPAL_ID_PATTERN.test(id))
        const prior = user(id)
        if (data.action === 'purgeFiles' || data.action === 'purgeUser') {
          const remove = data.action === 'purgeUser'
          const action = remove ? 'purge user' : 'purge files'
          check(data.confirm === id && id !== u.id, 'Confirm another account by typing its exact username')
          check(!remove || id !== legacyOwner, 'Change the configured legacy owner before deleting this account.')
          let incomplete = false
          transaction(db, () => {
            const target = user(id)
            check(current()?.admin && target?.deletedAt && target.deletedAt === data.deletedAt,
              'Deleted account changed. Refresh first.')
            let result
            try {
              result = purgeAccountStorage(root, id, remove)
            } catch {
              // Filesystem changes cannot be rolled back. Commit the failure audit and keep the identity reserved.
              log(`${action} incomplete`, id)
              incomplete = true
              return
            }
            if (remove) {
              revoke(id)
              db.prepare('DELETE FROM users WHERE id=?').run(id)
            }
            log(action, JSON.stringify({ id, ...result }))
          })
          if (incomplete) throw new AccountError(409, 'Cleanup incomplete. Check running jobs and storage, then refresh and retry.')
          return send({ ok: true })
        }
        if (data.action === 'delete' || data.action === 'restore') {
          const deleting = data.action === 'delete'
          check(data.confirm === id && id !== u.id, 'Confirm another account by typing its exact username')
          transaction(db, () => {
            const target = user(id)
            check(current()?.admin && target && !!target.deletedAt !== deleting, 'Account changed. Refresh first.')
            if (deleting && target.admin) {
              check(db.prepare('SELECT 1 FROM users WHERE admin=1 AND disabled=0 AND expires=0 AND id<>?').get(id),
                'Keep at least one active administrator without an expiration date')
            }
            // Reserve the identity: reusing it would grant access to existing workspaces and ACLs.
            db.prepare(`UPDATE users SET deletedAt=?,disabled=1,admin=0,hash=NULL,reset=1,
              attempts=0,locked=0 WHERE id=?`).run(deleting ? Date.now() : 0, id)
            revoke(id)
            log(deleting ? 'delete user' : 'restore user', id)
          })
          return send({ ok: true })
        }
        check(!prior?.deletedAt, 'This username is reserved. Restore it from Deleted first.')
        check(create === !prior, 'Account already exists or was removed')
        if (prior && data.revoke === true) {
          revoke(id)
          log('revoke sessions', id)
          return send({ ok: true })
        }
        check((quota === null || validBytes(quota)) && typeof admin === 'boolean' && typeof disabled === 'boolean' &&
          validBytes(expires) && expires <= 8640000000000000 && typeof name === 'string' && name.length <= 128 &&
          typeof email === 'string' && email.length <= 254)
        check(prior?.hash || password || disabled, 'Set a temporary password to activate this account')
        const hash = password ? await limited(id, () => passwordHash(password)) : prior?.hash ?? null
        transaction(db, () => {
          check(current()?.admin && JSON.stringify(user(id)) === JSON.stringify(prior), 'Account changed. Refresh first.')
          if (prior?.admin && (!admin || disabled || expires)) {
            check(db.prepare('SELECT 1 FROM users WHERE admin=1 AND disabled=0 AND expires=0 AND id<>?').get(id),
              'Keep at least one active administrator without an expiration date')
          }
          if (!prior) db.prepare('INSERT INTO users(id) VALUES(?)').run(id)
          db.prepare(`UPDATE users SET hash=?,admin=?,disabled=?,quota=?,expires=?,name=?,email=?,
            reset=?,attempts=0,locked=0 WHERE id=?`).run(hash, +admin, +disabled, quota, expires, name, email,
            password ? 1 : prior?.reset ?? 1, id)
          if (password || disabled || prior?.admin !== +admin) revoke(id)
          log(create ? 'create user' : 'edit user', JSON.stringify({ id, admin, disabled, expires,
            passwordReset: !!password, oldQuota: prior?.quota, quota }))
        })
        return send({ ok: true })
      }
      return await adminResources(root, url, req, res, send, log)
    } catch (error) {
      if (res.headersSent) return res.destroy()
      send({ error: error instanceof AccountError ? error.message : 'Account or storage operation failed' }, errorStatus(error))
    }
  }
}
