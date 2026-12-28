import fs from 'node:fs'
import os from 'node:os'
import path from 'node:path'
import { afterEach, describe, expect, it, vi } from 'vitest'
import viteConfig from '../vite.config'
import { apiPlugin } from './api-plugin'

describe('Vite test isolation', () => {
  afterEach(() => { vi.unstubAllEnvs() })

  it('rejects a profile supplied only by the Vite mode file', () => {
    const root = fs.mkdtempSync(path.join(os.tmpdir(), 'vite-profile-'))
    const cwd = vi.spyOn(process, 'cwd').mockReturnValue(root)
    try {
      vi.stubEnv('DVBFIXER_SERVER_PROFILE', undefined)
      fs.writeFileSync(path.join(root, '.env.development'), 'DVBFIXER_SERVER_PROFILE=oneq-demo\n')
      expect(() => viteConfig({ mode: 'development', command: 'serve' })).toThrow(/DVBFIXER_SERVER_PROFILE/)
    } finally {
      cwd.mockRestore()
      fs.rmSync(root, { recursive: true, force: true })
    }
  })

  it.each(['oneq-full', 'oneq-demo', 'oneq-pilot', 'unknown', ''])(
    'rejects profile %j for development and preview without blocking client builds', profile => {
      vi.stubEnv('DVBFIXER_SERVER_PROFILE', profile)
      for (const isPreview of [false, true]) {
        expect(() => viteConfig({ mode: 'development', command: 'serve', isPreview }))
          .toThrow(/DVBFIXER_SERVER_PROFILE/)
      }
      expect(() => viteConfig({ mode: 'production', command: 'build' })).not.toThrow()
    },
  )

  it.each(['test', 'development', 'production'])('selects API plugins safely in %s mode', async mode => {
    const config = await viteConfig({ mode, command: 'serve', isPreview: false, isSsrBuild: false })
    const names = config.plugins?.flat().flatMap(plugin =>
      plugin && typeof plugin === 'object' && 'name' in plugin ? [plugin.name] : [])
    if (mode === 'test') expect(names).not.toContain(apiPlugin().name)
    else expect(names).toContain(apiPlugin().name)
    expect(config.server?.open).toBe(mode !== 'test' && !process.env.CI)
  })
})
