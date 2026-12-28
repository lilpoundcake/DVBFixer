import { afterEach, describe, expect, it, vi } from 'vitest'
import fs from 'node:fs'
import os from 'node:os'
import path from 'node:path'
import { Readable } from 'node:stream'
import {
  cancelManagedJob, createManagedJob, getManagedJob, listManagedJobs, registerManagedJobApi,
  type ManagedJobRecord,
} from './managed-jobs'
import {
  createWorkspace, ensureWorkspaceMigration, listWorkspaces, loadWorkspace, saveWorkspace, workspaceRoot,
} from './workspace-api'
import {
  DEFAULT_MAX_UPLOAD_BYTES, DEFAULT_WORKSPACE_QUOTA_BYTES, initializeStorageQuota,
  workspaceLogicalBytes,
} from './storage-quota'
import { resetDvbfixerProcessAdmission } from './dvbfixer-runner'
import { pilotRequest } from './pilot'

const directories: string[] = []
const originalEnvironment = {
  executable: process.env.DVBFIXER_EXECUTABLE,
  args: process.env.DVBFIXER_ARGS,
}

async function apiRequest(dataRoot: string, method: string, url: string, body = '', contentType = 'application/json') {
  let middleware: ((req: any, res: any, next: () => void) => Promise<void>) | undefined
  const server = { middlewares: { use: (_route: string, handler: typeof middleware) => { middleware = handler } } }
  registerManagedJobApi(server as any, dataRoot)
  const incoming = Readable.from([body]) as Readable & {
    method: string; url: string; headers: Record<string, string>
  }
  incoming.method = method
  incoming.url = url
  incoming.headers = { 'content-type': contentType }
  let responseBody = ''
  const headers: Record<string, string> = {}
  const response = {
    statusCode: 0,
    setHeader: (name: string, value: unknown) => { headers[name.toLowerCase()] = String(value) },
    end: (value?: unknown) => { responseBody = value === undefined ? '' : String(value) },
  }
  await middleware!(incoming as any, response as any, () => {})
  return { status: response.statusCode, headers, body: responseBody ? JSON.parse(responseBody) : null }
}

function root(): string {
  const directory = fs.mkdtempSync(path.join(os.tmpdir(), 'dvbfixer-managed-jobs-'))
  directories.push(directory)
  ensureWorkspaceMigration(directory)
  return directory
}

function useNode(script: string): void {
  process.env.DVBFIXER_EXECUTABLE = process.execPath
  process.env.DVBFIXER_ARGS = JSON.stringify(['-e', script])
}

async function terminal(
  dataRoot: string,
  workspaceId: string,
  jobId: string,
  timeout = 3000,
): Promise<ManagedJobRecord> {
  const deadline = Date.now() + timeout
  while (Date.now() < deadline) {
    const record = getManagedJob(dataRoot, workspaceId, jobId)
    if (['succeeded', 'failed', 'cancelled'].includes(record.status)) return record
    await new Promise(resolve => setTimeout(resolve, 10))
  }
  throw new Error(`job ${jobId} did not finish`)
}

afterEach(() => {
  initializeStorageQuota({
    maxUploadBytes: DEFAULT_MAX_UPLOAD_BYTES,
    workspaceQuotaBytes: DEFAULT_WORKSPACE_QUOTA_BYTES,
  })
  for (const [key, value] of Object.entries({
    DVBFIXER_EXECUTABLE: originalEnvironment.executable,
    DVBFIXER_ARGS: originalEnvironment.args,
  })) {
    if (value === undefined) delete process.env[key]
    else process.env[key] = value
  }
  for (const directory of directories.splice(0)) fs.rmSync(directory, { recursive: true, force: true })
})

describe('managed DVBfixer jobs', () => {
  it.each([undefined, 'oneq-full'] as const)('publishes the same component and parametrization outputs (%s)', async profile => {
    const data = root()
    const workspace = listWorkspaces(data)[0]
    const workspaceId = workspace.id
    const dir = workspaceRoot(data, workspaceId)
    workspace.artifacts = ['ref.cif', 'input.pdb'].map(file => {
      fs.writeFileSync(path.join(dir, file), 'fixture')
      return { file, id: file, name: file, kind: 'structure' }
    })
    saveWorkspace(data, workspace)
    useNode(`
      const fs=require('node:fs'), args=process.argv.slice(1)
      if(args[0]==='parametrize'){
        for(const file of ['LIG.itp','LIG.gro','posre_LIG.itp']) fs.writeFileSync(file,'fixture')
      } else {
        if(args[2]!=='FAD'||!fs.existsSync(args[1])||!fs.existsSync(args[args.indexOf('--ccd-cif')+1])) process.exit(1)
        fs.mkdirSync('fixed')
        fs.writeFileSync('fixed/structure.pdb','END')
        fs.writeFileSync('fixed/provenance.json','{}')
      }`)
    for (const command of ['reconstruct-component', 'parametrize']) {
      const reconstruct = command === 'reconstruct-component'
      const job = createManagedJob(data, { workspaceId, command, inputFile: 'input.pdb',
        ...(reconstruct && { inputs: { component: 'FAD' } }),
        values: reconstruct ? { '--ccd-cif': 'ref.cif', '--ccd-sha256': 'a'.repeat(64), '--chain': 'a',
          '--residue': '123', '--bundle-name': 'fixed' } : { '--name': 'LIG' },
      }, 'local', 'test', profile)
      const finished = await terminal(data, workspaceId, job.id)
      expect(finished.status, finished.error).toBe('succeeded')
      const files = loadWorkspace(data, workspaceId).artifacts.filter(a => !a.hidden).map(a => path.basename(a.file))
      expect(files).toEqual(expect.arrayContaining(reconstruct ? ['structure.pdb', 'provenance.json']
        : ['LIG.itp', 'LIG.gro', 'posre_LIG.itp']))
    }
  })

  it('rejects pilot overrides before reservation and normalizes duplicate UI input and defaults', () => {
    const data = root()
    const workspaceId = createWorkspace(data, 'Pilot').id
    const inputFile = 'files/imports/test.pdb'
    const request = { workspaceId, command: 'renumber', inputFile, inputs: { input: inputFile }, fastaContent: '' }
    expect(pilotRequest({ ...request, values: { '--chain-scheme': [], '--scheme': 'seqres', '--rename': false } }))
      .toEqual({ workspaceId, command: 'renumber', inputFile, values: {} })
    for (const change of [
      { command: 'model' }, { inputs: { input: '../test.pdb' } }, { inputs: { input: [inputFile] } },
      { values: { '--scheme': 'imgt' } }, { values: { '--chain-scheme': ['A:kabat'] } },
      { values: { '--input-dir': '/data' } }, { fastaContent: '>A\nA' },
      { command: 'diagnose', values: { '--format': ['json'] } },
    ]) {
      expect(() => createManagedJob(data, { ...request, ...change }, 'local', 'test', 'oneq-pilot'))
        .toThrow(expect.objectContaining({ statusCode: 422, code: 'PILOT_OPERATION_DENIED' }))
    }
    expect(fs.readdirSync(path.join(workspaceRoot(data, workspaceId), 'runs'))).toEqual([])
  })

  it('reads fresh history across directory moves and skips unpublished records', () => {
    const dataRoot = root()
    const { id: workspaceId } = listWorkspaces(dataRoot)[0]
    const id = '00000000-0000-4000-8000-000000000001'
    const original = workspaceRoot(dataRoot, workspaceId)
    const relative = path.join('runs', `job_${id}`)
    fs.mkdirSync(path.join(original, relative), { recursive: true })
    expect(listManagedJobs(dataRoot, workspaceId)).toEqual([])
    expect(() => getManagedJob(dataRoot, workspaceId, id)).toThrowError(expect.objectContaining({ statusCode: 404 }))

    const moved = `${original}-moved`
    fs.renameSync(original, moved)
    const file = path.join(moved, relative, 'job.json')
    const record = { id, workspaceId, status: 'succeeded', createdAt: new Date().toISOString() }
    fs.writeFileSync(file, JSON.stringify(record))
    expect(listManagedJobs(dataRoot, workspaceId)).toEqual([record])
    fs.writeFileSync(file, '{')
    expect(() => getManagedJob(dataRoot, workspaceId, id)).toThrow(SyntaxError)
  })

  it('finishes diagnosis of B while model A remains running in the same workspace', async () => {
    resetDvbfixerProcessAdmission(2)
    const dataRoot = root(), workspace = listWorkspaces(dataRoot)[0]
    for (const name of ['a.pdb', 'b.pdb']) fs.writeFileSync(path.join(workspaceRoot(dataRoot, workspace.id), name), 'END\n')
    useNode(`if(process.argv.includes('model')) { setInterval(()=>{},1000) } else { console.log('diagnosis B') }`)
    const model = createManagedJob(dataRoot, { workspaceId: workspace.id, command: 'model', inputFile: 'a.pdb' })
    try {
      await vi.waitFor(() => expect(getManagedJob(dataRoot, workspace.id, model.id).status).toBe('running'))
      const diagnose = createManagedJob(dataRoot, { workspaceId: workspace.id, command: 'diagnose', inputFile: 'b.pdb' })
      const result = await terminal(dataRoot, workspace.id, diagnose.id)
      expect(result.status).toBe('succeeded')
      expect(fs.readFileSync(path.join(workspaceRoot(dataRoot, workspace.id), result.stdoutLog), 'utf8')).toContain('diagnosis B')
      expect(getManagedJob(dataRoot, workspace.id, model.id).status).toBe('running')
      expect(listManagedJobs(dataRoot, workspace.id).map(job => job.id)).toEqual(expect.arrayContaining([model.id, diagnose.id]))
      expect(() => createManagedJob(dataRoot, { workspaceId: workspace.id, command: 'prepare', inputFile: 'b.pdb' })).toThrow(/running/)
    } finally {
      cancelManagedJob(dataRoot, workspace.id, model.id)
      expect((await terminal(dataRoot, workspace.id, model.id)).status).toBe('cancelled')
    }
  })
  it('persists stage events and exposes them through the existing job API after completion', async () => {
    const dataRoot = root(), workspace = listWorkspaces(dataRoot)[0]
    fs.writeFileSync(path.join(workspaceRoot(dataRoot, workspace.id), 'input.pdb'), 'END\n')
    useNode(`const fs=require('node:fs');
      fs.writeSync(Number(process.env.DVBFIXER_JOB_PROGRESS_FD), '{"version":1,"stage":"validation"}\\n');
      if (process.env.DVBFIXER_JOB_TIMINGS === '1') fs.writeSync(Number(process.env.DVBFIXER_JOB_PROGRESS_FD),
        '{"version":1,"timings":{"total":3,"stages":[{"name":"prepare.rebuild","seconds":2,"calls":1}]}}\\n');
      fs.writeFileSync(process.argv[process.argv.indexOf('-o')+1], 'END\\n');`)
    const created = createManagedJob(dataRoot, { workspaceId: workspace.id, command: 'prepare', inputFile: 'input.pdb' })
    const finished = await terminal(dataRoot, workspace.id, created.id)
    expect(finished.status).toBe('succeeded')
    expect(finished.progress).toEqual({ version: 1, stage: 'validation' })
    const response = await apiRequest(dataRoot, 'GET', `/workspaces/${workspace.id}/jobs/${created.id}`)
    expect(response.status).toBe(200)
    expect(response.body.progress).toEqual(finished.progress)
    expect(response.body.timings).toEqual({ total: 3, stages: [{ name: 'prepare.rebuild', seconds: 2, calls: 1 }] })
  })
  it('pages newest completed jobs across readable workspaces without leaking private workspaces', async () => {
    const dataRoot = root()
    const visible = listWorkspaces(dataRoot)[0]
    const hidden = createWorkspace(dataRoot, 'Private', 'another-user')
    const writeJob = (workspaceId: string, number: number) => {
      const id = `00000000-0000-4000-8000-${String(number).padStart(12, '0')}`
      const outputDir = `runs/job_${id}`
      fs.mkdirSync(path.join(workspaceRoot(dataRoot, workspaceId), outputDir), { recursive: true })
      const record: ManagedJobRecord = { version: 1, id, workspaceId, status: 'succeeded',
        createdAt: '2026-01-01T00:00:00.000Z', startedAt: '2026-01-01T00:00:00.000Z',
        finishedAt: `2026-01-01T00:00:${String(number).padStart(2, '0')}.000Z`,
        command: 'diagnose', args: [], exitCode: 0, stdoutLog: `${outputDir}/stdout.log`,
        stderrLog: `${outputDir}/stderr.log`, outputDir, outputFile: null, requestedByPrincipalId: 'local' }
      fs.writeFileSync(path.join(workspaceRoot(dataRoot, workspaceId), outputDir, 'job.json'), JSON.stringify(record))
      return id
    }
    const first = writeJob(visible.id, 1), second = writeJob(visible.id, 2), third = writeJob(visible.id, 3)
    writeJob(hidden.id, 9)
    const newest = await apiRequest(dataRoot, 'GET', '/jobs?limit=2')
    expect(newest.status).toBe(200)
    expect(newest.body.jobs.map((job: ManagedJobRecord) => job.id)).toEqual([third, second])
    expect(newest.body.workspaceIds).not.toContain(hidden.id)
    expect(newest.body.activeJobs).toEqual([])
    expect(newest.body.nextCursor).toBeTruthy()
    const older = await apiRequest(dataRoot, 'GET', `/jobs?limit=2&before=${newest.body.nextCursor}`)
    expect(older.body.jobs.map((job: ManagedJobRecord) => job.id)).toEqual([first])
    expect(older.body.nextCursor).toBeNull()
    expect((await apiRequest(dataRoot, 'GET', '/jobs?limit=1000')).status).toBe(400)
    expect((await apiRequest(dataRoot, 'GET', '/jobs?before=bad')).status).toBe(400)
  })
  it.each(['prepare', 'minimize', 'model', 'split'])('compacts technical files for %s and preserves directly usable outputs', async command => {
    const dataRoot = root(), workspace = listWorkspaces(dataRoot)[0]
    fs.writeFileSync(path.join(workspaceRoot(dataRoot, workspace.id), 'input.pdb'), 'END\n')
    useNode(`
      const fs=require('node:fs'),path=require('node:path');
      const output=process.argv[process.argv.indexOf('-o')+1];
      if (${JSON.stringify(command)}==='split') {
        fs.mkdirSync(output,{recursive:true});fs.writeFileSync(path.join(output,'chain_A.pdb'),'END\\n');
      } else {fs.writeFileSync(output,'END\\n');fs.writeFileSync(output.replace(/\\.pdb$/,'.dat'),'{}');}
      fs.mkdirSync('temporary',{recursive:true});
      for(let i=0;i<30;i++)fs.writeFileSync(path.join('temporary',i+'.txt'),'diagnostics'.repeat(100));
    `)
    const created = createManagedJob(dataRoot, { workspaceId: workspace.id, command, inputFile: 'input.pdb' })
    const finished = await terminal(dataRoot, workspace.id, created.id)
    expect(finished.status).toBe('succeeded')
    expect(finished.outputFile).toMatch(/\.pdb$/)
    const directory = path.join(workspaceRoot(dataRoot, workspace.id), finished.outputDir)
    expect(fs.existsSync(path.join(directory, 'temporary'))).toBe(false)
    expect(fs.existsSync(path.join(directory, 'diagnostics.tar.gz'))).toBe(true)
    const artifacts = loadWorkspace(dataRoot, workspace.id).artifacts
    expect(artifacts.length).toBeLessThanOrEqual(4)
    expect(artifacts.every(item => item.run?.status === 'succeeded')).toBe(true)
    expect(artifacts.some(item => item.file.endsWith('/diagnostics.tar.gz'))).toBe(true)
  })

  it('retains failed native diffusion evidence without exposing partial structures as outputs', async () => {
    const dataRoot = root(), workspace = listWorkspaces(dataRoot)[0]
    fs.writeFileSync(path.join(workspaceRoot(dataRoot, workspace.id), 'input.pdb'), 'END\n')
    useNode(`
      const fs=require('node:fs'),path=require('node:path');
      const work=process.argv[process.argv.indexOf('--diffusion-work-parent')+1];
      fs.mkdirSync(path.join(work,'.private-run','raw'),{recursive:true});
      fs.writeFileSync(path.join(work,'.private-run','raw','candidate.pdb'),'partial');
      fs.mkdirSync(path.join(work,'.private-run','.cache'),{recursive:true});
      fs.writeFileSync(path.join(work,'.private-run','.cache','discard'),'cache');
      process.exit(2);
    `)
    const created = createManagedJob(dataRoot, { workspaceId: workspace.id, command: 'model', inputFile: 'input.pdb', values: { '--backend': 'diffusion' } })
    const finished = await terminal(dataRoot, workspace.id, created.id)
    expect(finished).toMatchObject({ status: 'failed', outputFile: null })
    const directory = path.join(workspaceRoot(dataRoot, workspace.id), finished.outputDir)
    const summary = JSON.parse(fs.readFileSync(path.join(directory, 'run-summary.json'), 'utf8'))
    expect(summary.diagnostics.files.map((item: { file: string }) => item.file)).toEqual(['.private-run/raw/candidate.pdb'])
    expect(loadWorkspace(dataRoot, workspace.id).artifacts.every(item => item.kind !== 'structure' && item.run?.status === 'failed')).toBe(true)
  })

  it('keeps non-prefix topology includes directly usable', async () => {
    const dataRoot = root(), workspace = listWorkspaces(dataRoot)[0]
    fs.writeFileSync(path.join(workspaceRoot(dataRoot, workspace.id), 'input.pdb'), 'END\n')
    useNode(`
      const fs=require('node:fs'),path=require('node:path');
      const out=process.argv[process.argv.indexOf('-o')+1];
      fs.writeFileSync(out,'#include "Chain_A.itp"\\n#include "posre_Chain_A.itp"\\n');
      fs.writeFileSync(path.join(path.dirname(out),'Chain_A.itp'),'topology');
      fs.writeFileSync(path.join(path.dirname(out),'posre_Chain_A.itp'),'restraints');
      fs.writeFileSync('scratch.txt','diagnostics');
    `)
    const created = createManagedJob(dataRoot, { workspaceId: workspace.id, command: 'top', inputFile: 'input.pdb' })
    const finished = await terminal(dataRoot, workspace.id, created.id)
    expect(finished).toMatchObject({ status: 'succeeded' })
    const directory = path.join(workspaceRoot(dataRoot, workspace.id), finished.outputDir)
    expect(fs.existsSync(path.join(directory, 'Chain_A.itp'))).toBe(true)
    expect(fs.existsSync(path.join(directory, 'posre_Chain_A.itp'))).toBe(true)
    expect(loadWorkspace(dataRoot, workspace.id).artifacts.filter(item => item.file.endsWith('.itp'))).toHaveLength(2)
    expect(fs.existsSync(path.join(directory, 'scratch.txt'))).toBe(false)
  })

  it('archives partial native evidence after cancellation', async () => {
    const dataRoot = root(), workspace = listWorkspaces(dataRoot)[0]
    fs.writeFileSync(path.join(workspaceRoot(dataRoot, workspace.id), 'input.pdb'), 'END\n')
    useNode(`
      const fs=require('node:fs'),path=require('node:path');
      const work=process.argv[process.argv.indexOf('--diffusion-work-parent')+1];
      fs.writeFileSync(path.join(work,'incomplete.pdb'),'partial');
      setInterval(()=>{},1000);
    `)
    const created = createManagedJob(dataRoot, { workspaceId: workspace.id, command: 'model', inputFile: 'input.pdb', values: { '--backend': 'diffusion' } })
    await vi.waitFor(() => {
      const record = getManagedJob(dataRoot, workspace.id, created.id)
      const native = record.args[record.args.indexOf('--diffusion-work-parent') + 1]
      expect(native && fs.existsSync(path.join(native, 'incomplete.pdb'))).toBe(true)
    })
    cancelManagedJob(dataRoot, workspace.id, created.id)
    const finished = await terminal(dataRoot, workspace.id, created.id)
    expect(finished).toMatchObject({ status: 'cancelled', outputFile: null })
    const summary = JSON.parse(fs.readFileSync(path.join(workspaceRoot(dataRoot, workspace.id), finished.outputDir, 'run-summary.json'), 'utf8'))
    expect(summary).toMatchObject({ status: 'cancelled', diagnostics: { files: [{ file: 'incomplete.pdb' }] } })
  })

  it.each([true, false])('archives native diffusion output without auto-loading rejected candidates (passed=%s)', async passed => {
    const dataRoot = root()
    const workspace = listWorkspaces(dataRoot)[0]
    fs.writeFileSync(path.join(workspaceRoot(dataRoot, workspace.id), 'input.pdb'), 'END\n')
    useNode(`
      const fs=require('node:fs'), path=require('node:path'), crypto=require('node:crypto');
      const out=process.argv[process.argv.indexOf('-o')+1]; fs.mkdirSync(out,{recursive:true});
      const references={};
      for(const label of ['pdb','dat','provenance','sampler_trace']) {
        const name='ranked-first.'+label, data=label==='provenance'?'{}':label; fs.writeFileSync(path.join(out,name),data);
        references[label]={path:name,sha256:crypto.createHash('sha256').update(data).digest('hex')};
      }
      fs.writeFileSync(path.join(out,'bundle.json'),JSON.stringify({schema_version:2,status:${JSON.stringify(passed ? 'success' : 'validation_failed')},
        candidates:[{candidate_id:'ranked-first',validation_passed:${passed},...references}]}));
    `)
    const created = createManagedJob(dataRoot, {
      workspaceId: workspace.id, command: 'model', inputFile: 'input.pdb', values: { '--backend': 'diffusion' },
    })
    const finished = await terminal(dataRoot, workspace.id, created.id)
    expect(finished.status).toBe('succeeded')
    expect(finished.outputFile).toBe(passed ? `${finished.outputDir}/result/ranked-first.pdb` : null)
    expect(finished.args).toContain('--diffusion-work-parent')
    const temporary = finished.args[finished.args.indexOf('--diffusion-work-parent') + 1]
    expect(fs.existsSync(temporary)).toBe(false)
    expect(loadWorkspace(dataRoot, workspace.id).artifacts.some(artifact => artifact.file.endsWith('/bundle.json'))).toBe(true)
    if (passed) {
      const immutable = path.join(workspaceRoot(dataRoot, workspace.id), finished.outputDir, 'result')
      const before = Object.fromEntries(fs.readdirSync(immutable).map(file => [file, fs.readFileSync(path.join(immutable, file), 'utf8')]))
      useNode(`
        const fs=require('node:fs'); const input=process.argv[2];
        if(!input.includes('_input_') || !fs.existsSync(input.replace(/\\.pdb$/,'.dat'))) process.exit(2);
        fs.writeFileSync(process.argv[process.argv.indexOf('-o')+1],fs.readFileSync(input));
      `)
      const next = createManagedJob(dataRoot, {
        workspaceId: workspace.id, command: 'prepare', inputFile: finished.outputFile!,
      })
      const prepared = await terminal(dataRoot, workspace.id, next.id)
      expect(prepared.status).toBe('succeeded')
      expect(prepared.outputFile).not.toContain('_input_')
      expect(Object.fromEntries(fs.readdirSync(immutable).map(file => [file, fs.readFileSync(path.join(immutable, file), 'utf8')]))).toEqual(before)
    }
  })

  it('retains mixed per-seed reports after relocation without promoting rejected coordinates', async () => {
    const dataRoot = root(), workspace = listWorkspaces(dataRoot)[0]
    fs.writeFileSync(path.join(workspaceRoot(dataRoot, workspace.id), 'input.pdb'), 'END\n')
    useNode(`
      const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto');
      const out=process.argv[process.argv.indexOf('-o')+1];fs.mkdirSync(out,{recursive:true});
      function write(name,text){const target=path.join(out,name);fs.mkdirSync(path.dirname(target),{recursive:true});
        fs.writeFileSync(target,text);return {path:name,sha256:crypto.createHash('sha256').update(text).digest('hex')};}
      const refs={};for(const label of ['pdb','dat','provenance','sampler_trace'])
        refs[label]=write('accepted.'+label,label==='provenance'?JSON.stringify({request_sha256:'a'.repeat(64)}):label);
      const validation={passed:true,hard_gate_failures:[],warnings:[]};
      const report={version:1,request_sha256:'a'.repeat(64),requested_seeds:[7,19,101],outcomes:[
        {seed:7,candidate_id:'accepted',status:'accepted',validation,coordinate:null},
        {seed:19,candidate_id:'rejected-19',status:'rejected',validation:{passed:false,hard_gate_failures:['angle'],
          warnings:['Final validation: d/ASP28A: angle = 79.1 degrees']},coordinate:write('rejected/seed-19.pdb','REJECTED')},
        {seed:101,candidate_id:null,status:'not_returned',validation:null,coordinate:null}]};
      const reportRef=write('seed-outcomes.json',JSON.stringify(report));
      write('bundle.json',JSON.stringify({schema_version:2,status:'success',seed_outcomes:reportRef,
        candidates:[{candidate_id:'accepted',seed:7,validation_passed:true,...refs}]}));
      console.log('Per-seed validation report: '+path.join(out,'seed-outcomes.json'));
    `)
    const created = createManagedJob(dataRoot, { workspaceId: workspace.id, command: 'model', inputFile: 'input.pdb',
      values: { '--backend': 'diffusion', '--diffusion-seed': '7, 19, 101' } })
    const finished = await terminal(dataRoot, workspace.id, created.id)
    expect(finished.status).toBe('succeeded')
    expect(finished.outputFile).toBe(`${finished.outputDir}/result/accepted.pdb`)
    expect(finished.diffusion?.report).toBe(`${finished.outputDir}/result/seed-outcomes.json`)
    expect(finished.diffusion?.outcomes.map(row => row.status)).toEqual(['accepted', 'rejected', 'not_returned'])
    const workspaceDirectory = workspaceRoot(dataRoot, workspace.id)
    expect(fs.existsSync(path.join(workspaceDirectory, finished.diffusion!.report))).toBe(true)
    const rejected = loadWorkspace(dataRoot, workspace.id).artifacts.find(artifact => artifact.file.endsWith('/rejected/seed-19.pdb'))
    expect(rejected).toMatchObject({ kind: 'artifact', name: '[rejected] seed-19.pdb', run: { status: 'succeeded' } })
    const stdout = fs.readFileSync(path.join(workspaceDirectory, finished.stdoutLog), 'utf8')
    const temporary = finished.args[finished.args.indexOf('--diffusion-work-parent') + 1]
    expect(stdout).not.toContain(temporary)
    expect(stdout).toContain(path.join(workspaceDirectory, finished.diffusion!.report))
  })
  it('exposes versioned workspace routes with the common error envelope', async () => {
    const dataRoot = root()
    const workspace = listWorkspaces(dataRoot)[0]
    const base = `/workspaces/${workspace.id}/jobs`

    const media = await apiRequest(dataRoot, 'POST', base, '{}', 'text/plain')
    expect(media.status).toBe(415)
    expect(media.body.error).toMatchObject({ code: 'UNSUPPORTED_MEDIA_TYPE' })
    expect(media.body.error.requestId).toMatch(/^req_/)

    const malformed = await apiRequest(dataRoot, 'POST', base, '{')
    expect(malformed.status).toBe(400)
    expect(malformed.body.error.code).toBe('INVALID_JSON')

    const unsupported = await apiRequest(dataRoot, 'POST', base, JSON.stringify({ command: 'unknown' }))
    expect(unsupported.status).toBe(422)
    expect(unsupported.body.error.code).toBe('UNSUPPORTED_OPERATION')

    const listed = await apiRequest(dataRoot, 'GET', base)
    expect(listed.status).toBe(200)
    expect(listed.body).toEqual([])
  })

  it('reports a missing command clearly', () => {
    const dataRoot = root()
    const workspace = listWorkspaces(dataRoot)[0]
    expect(() => createManagedJob(dataRoot, {
      workspaceId: workspace.id,
      command: undefined as unknown as string,
    })).toThrow('command is required')
  })

  it('persists a successful fake-CLI lifecycle and logs', async () => {
    const dataRoot = root()
    const workspace = listWorkspaces(dataRoot)[0]
    useNode("console.log('managed ok')")
    const created = createManagedJob(dataRoot, { workspaceId: workspace.id, command: 'doctor' })
    expect(created.status).toBe('queued')
    expect(created.id).toMatch(/^[0-9a-f-]{36}$/)

    const finished = await terminal(dataRoot, workspace.id, created.id)
    expect(finished.status).toBe('succeeded')
    expect(finished.startedAt).toBeTruthy()
    expect(finished.finishedAt).toBeTruthy()
    expect(finished.exitCode).toBe(0)
    expect(finished.args).toEqual([])
    const workspaceDirectory = workspaceRoot(dataRoot, workspace.id)
    expect(fs.readFileSync(path.join(workspaceDirectory, finished.stdoutLog), 'utf8')).toContain('managed ok')
    expect(fs.existsSync(path.join(workspaceDirectory, finished.outputDir, 'job.json'))).toBe(true)
    expect(listManagedJobs(dataRoot, workspace.id).map(job => job.id)).toContain(created.id)
    expect(finished.provenance).toMatchObject({
      apiVersion: 1, command: 'doctor', serviceVersion: 'unknown',
      request: { inputs: {}, values: {}, fastaSha256: null },
      resolvedInputs: [],
    })
    expect(finished.provenance!.outputs).toHaveLength(2) // report + compact run index
  })

  it('records reproducible input and output artifact provenance', async () => {
    const dataRoot = root()
    const workspace = listWorkspaces(dataRoot)[0]
    const inputFile = path.join(workspaceRoot(dataRoot, workspace.id), 'files', 'input.pdb')
    fs.mkdirSync(path.dirname(inputFile), { recursive: true })
    fs.writeFileSync(inputFile, 'END\n')
    saveWorkspace(dataRoot, {
      ...loadWorkspace(dataRoot, workspace.id),
      artifacts: [{ id: 'source-id', file: 'files/input.pdb', name: 'input.pdb', kind: 'structure' }],
    })
    useNode("const fs=require('node:fs');const i=process.argv.indexOf('-o');fs.writeFileSync(process.argv[i+1],'END\\n')")

    const created = createManagedJob(dataRoot, {
      workspaceId: workspace.id,
      command: 'renumber',
      inputs: { input: 'files/input.pdb' },
      values: { '--number-from-1': true },
    }, 'local', '9.9.9')
    const finished = await terminal(dataRoot, workspace.id, created.id)

    expect(finished.status).toBe('succeeded')
    expect(finished.provenance).toMatchObject({
      serviceVersion: '9.9.9', dvbfixerVersion: '9.9.9',
      request: {
        inputs: { input: 'files/input.pdb' },
        values: { '--number-from-1': true },
      },
      resolvedInputs: [{ artifactId: 'source-id', file: 'files/input.pdb' }],
    })
    expect(finished.provenance!.resolvedInputs[0].sha256).toMatch(/^[a-f0-9]{64}$/)
    expect(finished.provenance!.outputs).toHaveLength(2) // structure + compact run index
    const artifact = loadWorkspace(dataRoot, workspace.id).artifacts
      .find(candidate => candidate.id === finished.provenance!.outputs[0].artifactId)!
    expect(artifact.workflowProvenance?.outputs[0].sha256)
      .toBe(finished.provenance!.outputs[0].sha256)
  })

  it('publishes diagnose findings when the CLI uses its documented exit code 1', async () => {
    const dataRoot = root()
    const workspace = listWorkspaces(dataRoot)[0]
    const input = path.join(workspaceRoot(dataRoot, workspace.id), 'input.pdb')
    fs.writeFileSync(input, 'END\n')
    useNode("const fs=require('node:fs');const i=process.argv.indexOf('-o');fs.writeFileSync(process.argv[i+1],'finding\\n');process.exit(1)")
    const created = createManagedJob(dataRoot, {
      workspaceId: workspace.id, command: 'diagnose', inputFile: 'input.pdb',
    })
    const finished = await terminal(dataRoot, workspace.id, created.id)
    expect(finished).toMatchObject({ status: 'succeeded', exitCode: 1 })
    expect(finished.outputFile).toMatch(/\.txt$/)
    expect(finished.provenance!.outputs).toHaveLength(2) // findings + compact run index
  })

  it('rejects concurrent jobs in one workspace and cancels the active process', async () => {
    const dataRoot = root()
    const workspace = listWorkspaces(dataRoot)[0]
    useNode(`require('node:fs').writeSync(Number(process.env.DVBFIXER_JOB_PROGRESS_FD),
      '{"version":1,"stage":"sampling","completed":1,"total":4}\\n'); setInterval(() => {}, 1000)`)
    const created = createManagedJob(dataRoot, { workspaceId: workspace.id, command: 'doctor' })
    expect(() => createManagedJob(dataRoot, { workspaceId: workspace.id, command: 'doctor' }))
      .toThrow(/already running/)
    await vi.waitFor(() => expect(getManagedJob(dataRoot, workspace.id, created.id).progress)
      .toEqual({ version: 1, stage: 'sampling', completed: 1, total: 4 }))
    expect(getManagedJob(dataRoot, workspace.id, created.id).status).toBe('running')
    cancelManagedJob(dataRoot, workspace.id, created.id)
    const finished = await terminal(dataRoot, workspace.id, created.id)
    expect(finished.status).toBe('cancelled')
    expect(finished.progress).toEqual({ version: 1, stage: 'sampling', completed: 1, total: 4 })
    expect(finished.finishedAt).toBeTruthy()
    expect(fs.readFileSync(path.join(workspaceRoot(dataRoot, workspace.id), finished.stderrLog), 'utf8'))
      .toContain('cancelled')
  })

  it('tracks simultaneous workspace jobs and stops one without affecting the other', async () => {
    const dataRoot = root(), firstWorkspace = listWorkspaces(dataRoot)[0], secondWorkspace = createWorkspace(dataRoot, 'Second')
    resetDvbfixerProcessAdmission(2)
    useNode(`const fs=require('node:fs');
      fs.writeSync(Number(process.env.DVBFIXER_JOB_PROGRESS_FD), '{"version":1,"stage":"sampling","seed":19}\\n');
      console.log('working');setInterval(()=>{if(fs.existsSync('finish'))process.exit(0)},10)`)
    const first = createManagedJob(dataRoot, { workspaceId: firstWorkspace.id, command: 'doctor' })
    const second = createManagedJob(dataRoot, { workspaceId: secondWorkspace.id, command: 'doctor' })
    try {
      await vi.waitFor(() => {
        for (const job of [first, second]) expect(getManagedJob(dataRoot, job.workspaceId, job.id))
          .toMatchObject({ status: 'running', progress: { stage: 'sampling', seed: 19 } })
      })
      cancelManagedJob(dataRoot, first.workspaceId, first.id)
      expect((await terminal(dataRoot, first.workspaceId, first.id)).status).toBe('cancelled')
      expect(getManagedJob(dataRoot, second.workspaceId, second.id).status).toBe('running')
      fs.writeFileSync(path.join(workspaceRoot(dataRoot, second.workspaceId), second.outputDir, 'finish'), 'done')
      expect((await terminal(dataRoot, second.workspaceId, second.id)).status).toBe('succeeded')
    } finally {
      for (const job of [first, second]) cancelManagedJob(dataRoot, job.workspaceId, job.id)
      await Promise.all([first, second].map(job => terminal(dataRoot, job.workspaceId, job.id)))
      resetDvbfixerProcessAdmission()
    }
  })

  it('does not publish outputs after the initiating writer loses access', async () => {
    const dataRoot = root()
    const workspace = saveWorkspace(dataRoot, {
      ...createWorkspace(dataRoot, 'Secured', 'owner'),
      acl: [{ principalId: 'writer', role: 'writer' }],
      artifacts: [{ id: 'input', file: 'files/input.pdb', name: 'input.pdb', kind: 'structure' }],
    })
    const input = path.join(workspaceRoot(dataRoot, workspace.id), 'files', 'input.pdb')
    fs.mkdirSync(path.dirname(input), { recursive: true })
    fs.writeFileSync(input, 'END\n')
    useNode("const fs=require('node:fs');const i=process.argv.indexOf('-o');setTimeout(()=>fs.writeFileSync(process.argv[i+1],'END\\n'),100)")
    const created = createManagedJob(dataRoot, {
      workspaceId: workspace.id, command: 'renumber', inputs: { input: 'files/input.pdb' },
    }, 'writer')
    const latest = loadWorkspace(dataRoot, workspace.id)
    saveWorkspace(dataRoot, { ...latest, acl: [] })

    const finished = await terminal(dataRoot, workspace.id, created.id)
    expect(finished.status).toBe('failed')
    expect(finished.error).toContain('workspace not found')
    expect(loadWorkspace(dataRoot, workspace.id).artifacts).toHaveLength(1)
  })

  it('removes generated payloads when a child exceeds the workspace quota', async () => {
    const dataRoot = root()
    const workspace = listWorkspaces(dataRoot)[0]
    const workspaceDirectory = workspaceRoot(dataRoot, workspace.id)
    initializeStorageQuota({
      maxUploadBytes: DEFAULT_MAX_UPLOAD_BYTES,
      workspaceQuotaBytes: workspaceLogicalBytes(workspaceDirectory) + 70 * 1024,
    })
    useNode("require('node:fs').writeFileSync('large.pdb','x'.repeat(100*1024))")

    const created = createManagedJob(dataRoot, { workspaceId: workspace.id, command: 'doctor' })
    const finished = await terminal(dataRoot, workspace.id, created.id)

    expect(finished.status).toBe('failed')
    expect(finished.error).toContain('workspace quota exceeded')
    const files = fs.readdirSync(path.join(workspaceDirectory, finished.outputDir), { recursive: true })
    expect(files.some(file => String(file).endsWith('.pdb'))).toBe(false)
  })

  it('does not acquire the workspace run lock when quota admission fails', async () => {
    const dataRoot = root()
    const workspace = listWorkspaces(dataRoot)[0]
    const workspaceDirectory = workspaceRoot(dataRoot, workspace.id)
    initializeStorageQuota({
      maxUploadBytes: DEFAULT_MAX_UPLOAD_BYTES,
      workspaceQuotaBytes: workspaceLogicalBytes(workspaceDirectory) + 1,
    })
    expect(() => createManagedJob(dataRoot, { workspaceId: workspace.id, command: 'doctor' }))
      .toThrow(/workspace quota exceeded/)

    initializeStorageQuota({
      maxUploadBytes: DEFAULT_MAX_UPLOAD_BYTES,
      workspaceQuotaBytes: DEFAULT_WORKSPACE_QUOTA_BYTES,
    })
    useNode('process.exit(0)')
    const accepted = createManagedJob(dataRoot, { workspaceId: workspace.id, command: 'doctor' })
    await expect(terminal(dataRoot, workspace.id, accepted.id)).resolves.toMatchObject({ status: 'succeeded' })
  })
})
