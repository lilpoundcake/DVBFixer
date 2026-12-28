import { apiFetch } from './api-client'

export async function accountRequest<T>(path: string, data?: unknown): Promise<T> {
  const signal = AbortSignal.timeout(30000)
  try {
    const response = await apiFetch(`/api/${path}`, data === undefined ? { signal, cache: 'no-store' } : {
      signal, method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(data),
    })
    const value = await response.json()
    if (!response.ok) throw new Error(value.error || `HTTP ${response.status}`)
    return value
  } catch (error) {
    if (signal.aborted) throw new Error(path === 'account/password'
      ? 'Password change timed out. Reload to check your session. If signed out, try your new password.'
      : 'Request timed out. Refresh to check the current state.')
    throw error
  }
}

export function bytes(size: number) {
  const units = ['B', 'KiB', 'MiB', 'GiB', 'TiB']
  const unit = Math.min(4, Math.floor(Math.log(Math.max(1, size)) / Math.log(1024)))
  return `${Number((size / 1024 ** unit).toFixed(2))} ${units[unit]}`
}
