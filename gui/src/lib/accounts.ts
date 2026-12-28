import { apiFetch } from './api-client'

export async function accountRequest<T>(path: string, data?: unknown): Promise<T> {
  const response = await apiFetch(`/api/${path}`, data === undefined ? { cache: 'no-store' } : {
    method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(data),
  })
  const value = await response.json()
  if (!response.ok) throw new Error(value.error || `HTTP ${response.status}`)
  return value
}

export function bytes(size: number) {
  const units = ['B', 'KiB', 'MiB', 'GiB', 'TiB']
  const unit = Math.min(4, Math.floor(Math.log(Math.max(1, size)) / Math.log(1024)))
  return `${Number((size / 1024 ** unit).toFixed(2))} ${units[unit]}`
}
