import { expect, it } from 'vitest'
import { formValues, workflowValues } from './workflow-backend-options'

it('fills new controls in existing workspaces without submitting hidden flags', () => {
  const saved = { zbs: { '--ph': 6, '--pin-input': false, '--retired': true } }
  const spec = [{ name: 'zbs', flags: [{ flag: '--ph', default: 7 }, { flag: '--pin-input', default: true },
    { flag: '--align-to-input', default: true }] }]
  const expected = { zbs: { '--ph': 6, '--pin-input': false, '--align-to-input': true } }
  expect(formValues(spec, formValues([], saved))).toEqual(expected)
  expect(formValues(spec, saved)).toEqual(expected)
  expect(formValues(spec, {}).zbs['--ph']).toBe(7)
})

it('only exposes context overrides for explicitly selected Protenix', () => {
  for (const model of ['', 'protpardelle']) {
    expect(workflowValues('model', { '--backend': 'diffusion', '--diffusion-model': model, '--diffusion-context': 'full' }))
      .not.toHaveProperty('--diffusion-context')
  }
  expect(workflowValues('model', { '--backend': 'diffusion', '--diffusion-model': 'protenix', '--diffusion-context': 'full' }))
    .toHaveProperty('--diffusion-context', 'full')
  expect(workflowValues('model', { '--backend': 'diffusion', '--diffusion-model': 'protenix', '--diffusion-context': 'none' }))
    .not.toHaveProperty('--diffusion-context')
})

it('removes inactive Modeller defaults when selecting diffusion', () => {
  expect(workflowValues('model', { '--backend': 'diffusion', '--md-level': 'fast', '--modeller-workers': 2, '--num-loops': 2, '--diffusion-seed': '7,11' }))
    .toEqual({ '--backend': 'diffusion', '--diffusion-seed': [7, 11] })
})

it('keeps ZBS prepare backend separate from its model backend', () => {
  expect(workflowValues('zbs', { '--model-backend': 'diffusion', '--backend': 'legacy', '--modeller-workers': 2, '--num-output': 1, '--diffusion-model': 'protenix' }))
    .toEqual({ '--model-backend': 'diffusion', '--backend': 'legacy', '--diffusion-model': 'protenix' })
})
