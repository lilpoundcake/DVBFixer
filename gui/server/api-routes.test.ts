import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest'
import fs from 'node:fs'
import os from 'node:os'
import path from 'node:path'
import connect from 'connect'
import { createHash } from 'node:crypto'
import { once } from 'node:events'
import { createWorkspace, deleteWorkspace } from './workspace-api'
import { apiPlugin } from './api-plugin'
import { parseAuthConfig } from './auth'
import { readServiceVersion, registerApiRoutes } from './api-routes'
import type { ApiMiddleware } from './http-types'
import { assertDvbfixerAvailable } from './cli-preflight'

// Route composition is independent of a developer's activated scientific env.
// cli-preflight.test.ts separately verifies the actual probe/error contract.
vi.mock('./cli-preflight', () => ({ assertDvbfixerAvailable: vi.fn() }))
beforeEach(() => { vi.mocked(assertDvbfixerAvailable).mockReset().mockReturnValue('dvbfixer 0.9.1') })

const temporaryDirectories: string[] = []

function temp(): string {
  const directory = fs.mkdtempSync(path.join(os.tmpdir(), 'dvbfixer-api-routes-test-'))
  temporaryDirectories.push(directory)
  fs.writeFileSync(path.join(directory, 'package.json'), JSON.stringify({ version: 'test' }))
  return directory
}

function registrar() {
  const mounts: string[] = []
  const host = {
    middlewares: {
      use: (mount: string, _middleware: ApiMiddleware) => { mounts.push(mount) },
    },
  }
  return { host, mounts }
}

afterEach(() => temporaryDirectories.splice(0).forEach(directory =>
  fs.rmSync(directory, { recursive: true, force: true })))

describe('host-neutral API composition', () => {
  it('limits demo route mounts', () => {
    const { host, mounts } = registrar()
    const authConfig = parseAuthConfig(JSON.stringify({
      version: 1, principals: [{ id: 'alice', tokenSha256: 'a'.repeat(64) }],
    }))
    registerApiRoutes(host, { projectRoot: temp(), profile: 'oneq-demo', authConfig })
    expect(mounts).not.toContain('/api/homology')
    expect(mounts).not.toContain('/api/trash')
    expect(mounts.filter(m => m === '/api/workspaces')).toHaveLength(2) // workspace and altlocs
    expect(mounts.filter(m => m === '/api/v1')).toHaveLength(3) // jobs, naming and fallback
  })
  it.each([undefined, 'oneq-full'] as const)('scopes bearer trash to the authenticated owner (%s)', async profile => {
    const root = temp()
    const app = connect()
    const token = Buffer.alloc(32, 7).toString('base64url')
    const authConfig = parseAuthConfig(JSON.stringify({ version: 1, principals: [
      { id: 'alice', tokenSha256: createHash('sha256').update(token).digest('hex') },
    ] }))
    registerApiRoutes({ middlewares: app }, { projectRoot: root, dataRoot: root, profile, authConfig })
    for (const owner of ['alice', 'Alice']) deleteWorkspace(root, createWorkspace(root, owner, owner).id, owner)
    const server = app.listen(0, '127.0.0.1')
    await once(server, 'listening')
    try {
      const address = server.address()
      if (!address || typeof address === 'string') throw new Error('Expected TCP server')
      const url = `http://127.0.0.1:${address.port}/api/trash?owner=Alice`
      const headers = { Authorization: `Bearer ${token}`, 'Content-Type': 'application/json' }
      expect((await fetch(url)).status).toBe(401)
      const bin = await (await fetch(url, { headers })).json()
      expect(bin.items).toMatchObject([{ name: 'alice' }])
      const body = JSON.stringify({ action: 'empty', snapshot: bin.snapshot })
      expect((await fetch(url, { headers, method: 'POST', body })).status).toBe(200)
      expect(fs.readdirSync(path.join(root, '_workspace_trash'))).toHaveLength(1)
    } finally { server.close() }
  })

  it('registers the complete route surface in stable order', () => {
    const projectRoot = temp()
    const { host, mounts } = registrar()

    registerApiRoutes(host, { projectRoot, dataRoot: path.join(projectRoot, 'data') })

    expect(mounts).toEqual([
      '/api',
      '/api',
      '/api',
      '/api',
      '/api/health',
      '/api/session',
      '/api/trash',
      '/api/workspaces',
      '/api/homology',
      '/api/v1', // persistent Homology modeling; legacy endpoint remains mounted
      '/api/workspaces', // alternate-state analysis and selection
      '/api/v1',
      '/api/v1',
      '/api/dvbfixer-spec',
      '/api/v1',
    ])
  })

  it('keeps Vite as a thin adapter over the shared composition', () => {
    const projectRoot = temp()
    const { host, mounts } = registrar()
    const plugin = apiPlugin()

    plugin.configureServer?.({
      config: { root: projectRoot },
      middlewares: host.middlewares,
    } as never)

    expect(mounts).toContain('/api/v1')
    expect(mounts).toContain('/api/workspaces')
    expect(assertDvbfixerAvailable).toHaveBeenCalledOnce()
  })

  it.each(['oneq-full', 'oneq-demo', 'oneq-pilot', 'unknown', ''])(
    'rejects Vite profile %j before reading the project or probing the CLI', profile => {
      const { host, mounts } = registrar()
      const plugin = apiPlugin({ DVBFIXER_SERVER_PROFILE: profile })
      expect(() => plugin.configureServer?.({
        get config() { throw new Error('Unexpected project access') },
        middlewares: host.middlewares,
      } as never)).toThrow(/DVBFIXER_SERVER_PROFILE/)
      expect(assertDvbfixerAvailable).not.toHaveBeenCalled()
      expect(mounts).toEqual([])
    },
  )

  it('does not initialize routes when the CLI startup prerequisite fails', () => {
    const projectRoot = temp()
    const { host, mounts } = registrar()
    vi.mocked(assertDvbfixerAvailable).mockImplementation(() => { throw new Error('CLI unavailable') })
    const plugin = apiPlugin({})
    expect(() => plugin.configureServer?.({
      config: { root: projectRoot }, middlewares: host.middlewares,
    } as never)).toThrow('CLI unavailable')
    expect(mounts).toEqual([])
  })

  it('rejects remotely bound Vite API hosting without authentication', () => {
    const projectRoot = temp()
    const { host } = registrar()
    const plugin = apiPlugin({})
    expect(() => plugin.configureServer?.({
      config: { root: projectRoot, server: { host: '0.0.0.0' } },
      middlewares: host.middlewares,
    } as never)).toThrow(/AUTH_PRINCIPALS/)
  })

  it('requires authoritative package version metadata', () => {
    const projectRoot = temp()
    expect(readServiceVersion(projectRoot)).toBe('test')

    fs.writeFileSync(path.join(projectRoot, 'package.json'), JSON.stringify({ version: '' }))
    expect(() => readServiceVersion(projectRoot)).toThrow(/service version/)

    fs.rmSync(path.join(projectRoot, 'package.json'))
    const { host } = registrar()
    expect(() => registerApiRoutes(host, { projectRoot })).toThrow(/service version/)
  })
})
