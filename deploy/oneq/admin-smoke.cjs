// Local, disposable Chrome acceptance test. Never use an existing production volume.
const { chromium } = require('playwright-core')
const { execFileSync } = require('node:child_process')
const { randomBytes } = require('node:crypto')
const assert = require('node:assert/strict')
const docker = (...args) => execFileSync('docker', args, { encoding: 'utf8' }).trim()
const secret = () => randomBytes(24).toString('base64url')

async function check() {
  const image = process.argv[2] || 'dvbfixer:oneq-admin'
  const volume = docker('volume', 'create')
  const initial = secret()
  const changed = secret()
  let browser, container
  function start(bootstrap) {
    if (bootstrap) process.env.DVBFIXER_BOOTSTRAP_ADMIN_PASSWORD = initial
    container = docker('run', '-d', '--platform', 'linux/amd64', '--read-only', '--tmpfs', '/tmp',
      '-p', '127.0.0.1::5173', '-v', `${volume}:/data`, '-e', 'DVBFIXER_GUI_DATA_DIR=/data',
      '-e', 'DVBFIXER_ALLOW_INSECURE_REMOTE=1', '-e', 'DVBFIXER_HOST=0.0.0.0',
      '-e', 'DVBFIXER_BOOTSTRAP_ADMIN_USERNAME=operator',
      ...(bootstrap ? ['-e', 'DVBFIXER_BOOTSTRAP_ADMIN_PASSWORD'] : []), image)
    delete process.env.DVBFIXER_BOOTSTRAP_ADMIN_PASSWORD
    return `http://${docker('port', container, '5173/tcp')}`
  }
  try {
    let base = start(true)
    browser = await chromium.launch({ channel: 'chrome' })
    const page = await browser.newPage()
    page.setDefaultTimeout(15000)
    page.on('pageerror', e => console.error(e.message))
    const button = name => page.getByRole('button', { name, exact: true })
    const field = name => page.locator(`input[name="${name}"]`)
    const tab = name => page.getByRole('tab', { name, exact: true })
    async function login(password) {
      await page.goto(`${base}/admin`, { waitUntil: 'commit' })
      await field('id').fill('operator')
      await field('password').fill(password)
      await button('Sign in').click()
    }
    async function ready() {
      const deadline = Date.now() + 30000
      while (Date.now() < deadline) {
        if (docker('inspect', '-f', '{{.State.Running}}', container) !== 'true') throw Error('Container stopped')
        try { if ((await fetch(`${base}/api/health`)).ok) return } catch { /* still starting */ }
        await new Promise(resolve => setTimeout(resolve, 300))
      }
      throw Error('Startup timeout')
    }
    await ready()
    await login(initial)
    await field('old').fill(initial)
    await field('password').fill(changed)
    await field('confirm').fill(changed)
    // Hold one request at the proxy, then retry from the same form.
    let release
    const stalled = new Promise(resolve => { release = resolve })
    await page.route('**/api/account/password', async route => {
      await stalled
      await route.abort()
    }, { times: 1 })
    await button('Change password').click()
    await button('Changing password…').waitFor()
    await page.getByText(/Password change timed out/).waitFor({ timeout: 40000 })
    release()
    await field('old').fill('incorrect-current-password')
    await button('Change password').click()
    await page.getByText('Incorrect current password').waitFor()
    await field('old').fill(initial)
    await button('Change password').click()
    await page.getByText('Password changed. Sign in with your new password.').waitFor()
    await button('Sign in').waitFor()
    assert.equal(await field('password').inputValue(), '')
    await field('id').fill('operator')
    await field('password').fill(changed)
    await button('Sign in').click()
    await tab('Users').click()
    await button('Add user').click()
    await field('id').fill('analyst')
    await button('Generate temporary password').click()
    const generated = await field('password').inputValue()
    assert.ok(/^[A-Za-z0-9_-]{24}$/.test(generated))
    await page.evaluate(() => {
      Object.defineProperty(navigator, 'clipboard', { value: { writeText: async text => { window.copied = text } } })
    })
    await button('Copy temporary password').click()
    await page.getByText('Password copied.').waitFor()
    assert.ok(await page.evaluate(() => window.copied === document.querySelector('input[name=password]').value))
    await field('quota').fill('0.5')
    await button('Save').click()
    await page.getByText('analyst', { exact: true }).waitFor()
    await page.getByRole('row').filter({ hasText: 'analyst' }).getByRole('button', { name: 'Edit', exact: true }).click()
    assert.equal(await page.locator('input[type=password]').count(), 0)
    await page.getByLabel('Reset password and sign out all sessions').check()
    await button('Generate temporary password').click()
    assert.ok((await field('password').inputValue()) !== generated)
    await page.getByLabel('Reset password and sign out all sessions').uncheck()
    assert.equal(await field('password').count(), 0)
    await button('Cancel').click()
    await tab('Storage').click()
    await field('defaultQuota').fill('2')
    const saved = page.waitForResponse(r => r.url().endsWith('/admin/settings'))
    await button('Save limits').click()
    assert.equal((await saved).status(), 200)
    await tab('Audit').click()
    await page.getByText('create user', { exact: true }).waitFor()
    await page.getByRole('link', { name: 'Workspace', exact: true }).click()
    const account = page.getByRole('link', { name: 'My account · operator' })
    assert.equal(await account.innerText(), 'operator')
    const refresh = button('Refresh').first()
    const footer = refresh.locator('..')
    await footer.getByText(/Storage: .* \/ 2 GiB/).waitFor()
    await footer.getByRole('progressbar', { name: 'Storage usage' }).waitFor()
    const usage = page.waitForResponse(r => r.url().endsWith('/api/account'))
    await refresh.click()
    assert.equal((await usage).status(), 200)
    const picker = page.locator('input[type=file]').first()
    assert.equal(await picker.getAttribute('accept'), null)
    const uploaded = page.waitForResponse(r => r.url().endsWith('/import'))
    await picker.setInputFiles({ name: 'example.binary', mimeType: 'application/octet-stream', buffer: Buffer.from([0, 255, 1]) })
    assert.equal((await uploaded).status(), 201)
    const opened = page.waitForEvent('popup')
    await account.click()
    const profile = await opened
    await profile.getByText(/of 2 GiB used/).waitFor()
    assert.equal(await profile.locator('input[type=password]').count(), 0)
    await profile.getByRole('button', { name: 'Edit profile' }).click()
    await profile.locator('input[name=name]').fill('Support team')
    await profile.locator('input[name=email]').fill('support@example.org')
    await profile.getByRole('button', { name: 'Save profile' }).click()
    await profile.getByText('Profile saved.').waitFor()
    await profile.reload()
    await profile.getByText('support@example.org').waitFor()
    await profile.getByRole('button', { name: 'Change password' }).click()
    await profile.locator('input[name=old]').waitFor()
    await profile.getByRole('button', { name: 'Cancel' }).click()
    await profile.getByText(/of 2 GiB used/).waitFor()
    await profile.close()
    await account.getByText('Support team').waitFor()
    await button('Sign out').click()
    await button('Sign in').waitFor()
    docker('rm', '-f', container)
    container = undefined
    base = start(false)
    await ready()
    await login(changed)
    await tab('Users').click()
    assert.equal(await page.locator('input[type=password]').count(), 0)
    await page.getByText('analyst', { exact: true }).waitFor()
    await button('Delete').click()
    assert.ok(await button('Delete user').isDisabled())
    await page.getByLabel('Type analyst to confirm').fill('analyst')
    await button('Delete user').click()
    await button('Deleted (1)').click()
    await button('Restore').click()
    await page.getByLabel('Type analyst to confirm').fill('analyst')
    await button('Restore user').click()
    await page.getByText('Disabled', { exact: true }).waitFor()
    await tab('Storage').click()
    assert.equal(await field('defaultQuota').inputValue(), '2')
    console.log('Chrome: password timeout/retry, one-time reset, repeat login, profile editing, workspace storage, quotas, audit and volume restart passed')
  } catch (error) {
    if (container) console.error(docker('logs', '--tail', '12', container))
    throw error
  } finally {
    await browser?.close()
    if (container) docker('rm', '-f', container)
    docker('volume', 'rm', volume)
  }
}
check().catch(error => { console.error(error); process.exitCode = 1 })
