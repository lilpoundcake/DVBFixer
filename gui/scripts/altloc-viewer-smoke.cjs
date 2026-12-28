// Run with playwright-core on NODE_PATH and local Chrome. No server data or CLI required.
const { chromium } = require('playwright-core')
const assert = require('node:assert/strict')

async function check() {
  const { createServer } = await import('vite')
  const entry = `
      import React from 'react'
      import ReactDOM from 'react-dom/client'
      import { MolstarViewer } from '/src/components/MolstarViewer.tsx'
      import { AltlocTable } from '/src/components/AltlocTable.tsx'
      import { useAltlocViewer } from '/src/hooks/useAltlocViewer.ts'
      import { useStructureStore } from '/src/stores/structureStore.ts'
      import { useWorkspaceStore } from '/src/stores/workspaceStore.ts'
      import { useAltlocStore } from '/src/stores/altlocStore.ts'
      const h = React.createElement
      useWorkspaceStore.setState({active:{id:'w',artifacts:[{id:'p',file:'test.pdb',name:'test'}]},update:()=>{}})
      window.inspect = () => {
        const plugin = useStructureStore.getState().plugin
        if (!plugin?.canvas3d) return
        return {target:Array.from(plugin.canvas3d.camera.state.target),moving:plugin.canvas3d.camera.transition.inTransition,
          error:useAltlocStore.getState().sessions.w?.error,
          components:plugin.managers.structure.hierarchy.current.structures.flatMap(s=>s.components.map(c=>[
            c.key, c.cell.state.isHidden, c.cell.obj.data.elementCount,c.representations[0]?.cell.transform.params.type.params.alpha
          ]))}
      }
      window.load = (report) => useAltlocStore.getState().patch('w',{input:'p',report,choices:{one:'A',two:'A'},activeKey:'one'})
      function App(){
        useAltlocViewer()
        return h('div',null,h('div',{style:{position:'relative',height:420}},h(MolstarViewer)),h('div',{style:{height:260}},h(AltlocTable)))
      }
      ReactDOM.createRoot(document.getElementById('root')).render(h(App))
    `
  const vite = await createServer({ mode: 'test', server: { host: '127.0.0.1', port: 0, open: false },
    plugins: [{ name: 'altloc-test', enforce: 'pre', load(id) { if (id.endsWith('/src/main.tsx')) return entry } }] })
  let browser
  try {
    await vite.listen()
    browser = await chromium.launch({ channel: 'chrome', args: ['--enable-unsafe-swiftshader'] })
    const page = await browser.newPage()
    page.on('pageerror', e => console.error(e.message))
    page.on('console', m => { if (m.type() === 'error') console.error(m.text().slice(0, 250)) })
    await page.goto(vite.resolvedUrls.local[0])
    await page.waitForFunction(() => window.inspect?.())
    let pdb = ''
    const residues = ['one','two'].map((key,i) => {
      const n = 3*i+1
      for (const [j,atom] of [' CA  ',' CB A',' CB B'].entries()) {
        pdb += `ATOM  ${String(n+j).padStart(5)} ${atom}ALA C${String(i+1).padStart(4)}    ${(i*40+j).toFixed(3).padStart(8)}   2.000   3.000  ${j?'0.50':'1.00'} 20.00           C  \n`
      }
      return {key,model:1,chain:'C',residueNumber:String(i+1),insertionCode:'',occurrence:1,sharedSerials:[n],warnings:[],
        states:['A','B'].map((label,j)=>({label,residueName:'ALA',occupancy:.5,atomCount:1,serials:[n+j+1]}))}
    })
    await page.evaluate(report=>window.load(report),{residues,normalizedPdb:pdb+'END\n',normalizedSha256:'test',warnings:[]})
    const rows = page.locator('tbody tr')
    for (const [i,checkbox] of [[0,false],[3,true],[1,false]]) {
      await rows.nth(i).locator(checkbox?'input':'td:nth-child(4)').click()
      const x = i>=2 ? 40 : 0
      await page.waitForFunction(x=>Math.abs(window.inspect().target[0]-x)<3 && window.inspect().components.length>=4 &&
        window.inspect().target[2]>2.99,x,{timeout:5000})
        .catch(async e=>{ console.error(await page.evaluate(()=>window.inspect())); throw e })
      // Check the final camera after the initial fit and any delayed orientation.
      await page.waitForFunction(() => !window.inspect().moving)
      assert.equal(await rows.nth(i).evaluate(el=>el.classList.contains('Mui-selected')),true)
      const { components, target, error } = await page.evaluate(()=>window.inspect())
      assert.equal(error, '')
      assert.ok(Math.abs(target[0]-x)<3)
      for (const [j,label] of ['A','B'].entries()) {
        const state = components.find(([key]) => key.endsWith('altloc-'+label))
        assert.deepEqual(state.slice(2), [1, i%2===j ? 1 : .25])
      }
    }
    assert.equal(await rows.nth(0).locator('input').isChecked(), true)
    assert.equal(await rows.nth(3).locator('input').isChecked(), true)
    for (const mode of ['Selected only','All alternatives']) {
      await page.getByRole('combobox').click()
      await page.getByRole('option',{ name:mode }).click()
      await page.waitForFunction(selected=>{
        const { components } = window.inspect()
        const a = components.find(([key])=>key.endsWith('altloc-A'))
        const b = components.find(([key])=>key.endsWith('altloc-B'))
        return b?.[3]===1 && (selected ? !a && b[2]===2 : a?.[3]===1 && b[2]===1)
      },mode==='Selected only',{timeout:5000})
    }
    console.log('Chrome Mol*: residue focus, Keep, row preview and all three display modes passed')
  } finally { await browser?.close(); await vite.close() }
}
check().catch(e=>{console.error(e);process.exitCode=1})
