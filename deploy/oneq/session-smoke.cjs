// Run against the disposable container started by smoke.py --browser.
const { chromium } = require('playwright-core')
const assert = require('node:assert/strict')
const { base, tokens } = JSON.parse(require('node:fs').readFileSync(0, 'utf8'))

async function check() {
  const browser = await chromium.launch({ channel: 'chrome' })
  try {
    const page = await browser.newPage()
    const input = page.locator('input[type=password]:enabled')
    async function login(user) {
      await input.fill(tokens[user])
      await page.getByRole('button', { name: 'Continue' }).click()
      await page.getByText(`${user}-private`, { exact: true }).waitFor()
    }
    await page.goto(base)
    await login('alice')
    await page.getByRole('button', { name: 'Sign out' }).click()
    await input.waitFor()
    // Detect even a transient display before the new workspace list arrives.
    await page.evaluate(() => {
      window.leaked = false
      new MutationObserver(() => {
        if (document.body.textContent.includes('alice-private')) window.leaked = true
      }).observe(document.body, { childList: true, subtree: true, characterData: true })
    })
    await login('bob')
    assert.equal(await page.evaluate(() => window.leaked), false)
    await page.route('**/api/workspaces', route => route.fulfill({ status: 401 }), { times: 1 })
    await page.getByRole('button', { name: 'Refresh', exact: true }).first().click()
    await input.waitFor()
    await login('alice')
    assert.equal(await page.getByText('bob-private').count(), 0)
    console.log('Same-tab logout, token change and session expiry passed')
  } finally {
    await browser.close()
  }
}

check().catch(error => { console.error(error); process.exitCode = 1 })
