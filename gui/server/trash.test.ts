import { randomUUID } from 'node:crypto'
import fs from 'node:fs'
import os from 'node:os'
import path from 'node:path'
import { expect, it, vi } from 'vitest'
import { changeTrash, trashEntries } from './trash'
import { createWorkspace, deleteWorkspace, loadWorkspace, workspaceRoot } from './workspace-api'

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
