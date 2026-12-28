import { defineConfig, loadEnv, type UserConfig } from 'vite'
import react from '@vitejs/plugin-react'
import path from 'path'
import fs from 'node:fs'
import { brotliCompressSync, constants, gzipSync } from 'node:zlib'
import { apiPlugin, assertLocalViteEnvironment } from './server/api-plugin'

export default defineConfig(({ mode, command }) => {
  if (command === 'serve') {
    assertLocalViteEnvironment(loadEnv(mode, process.cwd(), 'DVBFIXER_SERVER_PROFILE'))
  }
  return clientConfig(mode)
})

const clientConfig = (mode: string): UserConfig => ({
  plugins: [
    react(),
    {
      name: 'precompress-client',
      apply: 'build',
      writeBundle(options, bundle) {
        if (!options.dir) return
        for (const asset of Object.values(bundle)) {
          if (!/^assets\/[^/]+\.(js|css)$/.test(asset.fileName)) continue
          // Read final bytes after Vite replaces dynamic import preload markers.
          const file = path.join(options.dir, asset.fileName)
          const data = fs.readFileSync(file)
          if (data.length < 4096) continue
          fs.writeFileSync(`${file}.gz`, gzipSync(data))
          fs.writeFileSync(`${file}.br`, brotliCompressSync(data, { params: { [constants.BROTLI_PARAM_QUALITY]: 6 } }))
        }
      },
    },
    // Vitest uses Vite configuration, but must not migrate/lock live projects
    // or start the development API while collecting unit tests.
    ...(mode === 'test' ? [] : [apiPlugin()]),
  ],
  server: {
    open: mode !== 'test' && !process.env.CI,
  },
  resolve: {
    alias: {
      '@': path.resolve(__dirname, './src'),
    },
  },
  optimizeDeps: {
    include: [
      'style-to-js',
      'style-to-object',
      'hast-util-to-jsx-runtime',
      'react-markdown',
    ],
  },
  ssr: {
    noExternal: ['molstar'],
  },
})
