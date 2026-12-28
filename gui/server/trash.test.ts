import { randomUUID } from 'node:crypto'
import fs from 'node:fs'
import os from 'node:os'
import path from 'node:path'
import { expect, it, vi } from 'vitest'
import { changeTrash, emptyTrash, trashEntries } from './trash'
import { acquireWorkspaceRunLock } from './workspace-lock'
import { createWorkspace, deleteWorkspace, loadWorkspace, migrateWorkspaceOwnership, workspaceRoot } from './workspace-api'

it('transfers only provisional deleted projects when authentication is enabled', () => {
  const root = fs.mkdtempSync(path.join(os.tmpdir(), 'trash-'))
  const policy = { trashDays: 0, trashSince: 0 }
  try {
    for (const provisional of [true, false]) {
      const { id } = createWorkspace(root, String(provisional), 'local', provisional)
      deleteWorkspace(root, id, 'local')
    }
    migrateWorkspaceOwnership(root, 'Alice', true)
    expect(trashEntries(root, policy, 'local').map(item => item.name)).toEqual(['false'])
    const [item] = trashEntries(root, policy, 'Alice')
    expect(item.name).toBe('true')
    changeTrash(root, item, 'restore', vi.fn())
    expect(loadWorkspace(root, item.id).ownerPrincipalId).toBe('Alice')
  } finally { fs.rmSync(root, { recursive: true, force: true }) }
})

it('empties large file and project trash while preserving busy workspaces and other owners', () => {
  const root = fs.mkdtempSync(path.join(os.tmpdir(), 'trash-'))
  const policy = { trashDays: 7, trashSince: Date.now() }
  const audit = vi.fn()
  const list = (owner = 'Alice') => trashEntries(root, policy, owner)
  try {
    const add = (name: string, owner = 'Alice') => {
      const { id } = createWorkspace(root, name, owner)
      const dir = path.join(workspaceRoot(root, id), '.trash')
      fs.mkdirSync(dir)
      for (let i = 0; i < 2; i++) {
        const file = path.join(dir, `${Date.now()}-${randomUUID()}-file${i}.bin`)
        fs.writeFileSync(file, '')
        fs.truncateSync(file, 70 * 1024 * 1024)
      }
      return id
    }
    const busy = add('running')
    add('available')
    deleteWorkspace(root, add('deleted'), 'Alice')
    add('private', 'alice')
    const release = acquireWorkspaceRunLock(root, busy, 'diagnose')
    try { expect(emptyTrash(root, list(), audit)).toBe(2) } finally { release() }
    expect(list().map(e => e.id)).toEqual([busy, busy])
    expect(emptyTrash(root, list(), audit)).toBe(0)
    expect(list()).toEqual([])
    expect(list('alice')).toHaveLength(2)
    expect(audit).toHaveBeenCalledTimes(5)
  } finally { fs.rmSync(root, { recursive: true, force: true }) }
})

it('preserves legacy trash until the grace period expires and never overwrites imports', () => {
  const root = fs.mkdtempSync(path.join(os.tmpdir(), 'trash-'))
  const policy = { trashDays: 7, trashSince: Date.now() }
  const audit = vi.fn()
  try {
    const { id } = createWorkspace(root, 'first', 'Alice')
    const project = workspaceRoot(root, id)
    const bin = path.join(project, '.trash')
    fs.mkdirSync(bin)
    const old = path.join(bin, `1600000000000-${randomUUID()}-old.pdb`)
    fs.writeFileSync(old, 'legacy')
    const target = path.join(project, 'files/imports/old.pdb')
    fs.mkdirSync(path.dirname(target), { recursive: true })
    fs.writeFileSync(target, 'new')
    expect(trashEntries(root, policy, 'alice')).toEqual([])
    expect(trashEntries(root, policy, undefined, true)).toEqual([])
    const [item] = trashEntries(root, policy, 'Alice')
    expect(() => changeTrash(root, item, 'restore', audit)).toThrow()
    expect(fs.readFileSync(target, 'utf8')).toBe('new')
    fs.unlinkSync(target)
    changeTrash(root, item, 'restore', audit)
    expect(fs.readFileSync(target, 'utf8')).toBe('legacy')
    expect(loadWorkspace(root, id).artifacts[0].file).toBe('files/imports/old.pdb')
    fs.writeFileSync(old, 'old')
    expect(trashEntries(root, { trashSince: 0, trashDays: 0 }, undefined, true)).toEqual([])
    const expired = trashEntries(root, { ...policy, trashSince: 0 }, undefined, true)
    changeTrash(root, expired[0], 'expire', audit)
    expect(fs.existsSync(old)).toBe(false)
    expect(audit).toHaveBeenCalledWith('expire trash', expect.stringContaining('old.pdb'))
    deleteWorkspace(root, id, 'Alice')
    const [deleted] = trashEntries(root, policy, 'Alice')
    const another = createWorkspace(root, 'first', 'alice')
    changeTrash(root, deleted, 'restore', audit)
    expect(loadWorkspace(root, another.id).ownerPrincipalId).toBe('alice')
    expect(loadWorkspace(root, id).ownerPrincipalId).toBe('Alice')
  } finally { fs.rmSync(root, { recursive: true, force: true }) }
})
