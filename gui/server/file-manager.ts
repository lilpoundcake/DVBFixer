import { execFile } from 'node:child_process'
import type { IncomingMessage } from 'node:http'
import path from 'node:path'
import { pathToFileURL } from 'node:url'
import { promisify } from 'node:util'

const execute = promisify(execFile)

export function localFileManagerRequest(req: IncomingMessage) {
  const peer = req.socket?.remoteAddress
  const host = req.headers.host
  return !!peer && ['127.0.0.1', '::1', '::ffff:127.0.0.1'].includes(peer) &&
    !!host && /^(localhost|127\.0\.0\.1|\[::1\])(:\d+)?$/i.test(host) &&
    [`http://${host}`, `https://${host}`].includes(req.headers.origin || '') &&
    req.headers['x-dvbfixer-reveal'] === '1'
}

/** Only called with absolute, server-resolved workspace paths. Never use a shell. */
export async function revealInFileManager(target: string, select: boolean) {
  const options = { timeout: 8000, windowsHide: true }
  if (process.platform === 'darwin') {
    await execute('/usr/bin/open', select ? ['-R', target] : [target], options)
  } else if (process.platform === 'win32') {
    // Explorer also exits with 1 when it delegates to an existing window.
    try {
      await execute('explorer.exe', select ? ['/select,', target] : [target], options)
    } catch (error) {
      if ((error as { code?: number }).code !== 1) throw error
    }
  } else {
    if (select) {
      try {
        await execute('dbus-send', ['--session', '--print-reply', '--dest=org.freedesktop.FileManager1',
          '/org/freedesktop/FileManager1', 'org.freedesktop.FileManager1.ShowItems',
          `array:string:${pathToFileURL(target).href.replaceAll(',', '%2C')}`, 'string:'], options)
        return
      } catch { /* Some desktop environments only support opening the parent. */ }
    }
    await execute('xdg-open', [select ? path.dirname(target) : target], options)
  }
}
