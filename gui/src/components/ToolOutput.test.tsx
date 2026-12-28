import { renderToStaticMarkup } from 'react-dom/server'
import { describe, expect, it, vi } from 'vitest'
import { ToolOutput } from './ToolOutput'
import { anchorRefinementNotices, forceFieldNotices, outputErrors } from '../lib/tool-output'

describe('tool output presentation', () => {
  it('promotes a fatal Minimize FF coverage error above the selection and deduplicates stderr', () => {
    const error = 'Error: FF coverage: OpenMM particle count differs from the final topology'
    const stderr = `!!! ERROR !!! ${error}\nDIAGNOSTIC SUMMARY: 1 error(s), 0 warning(s)\n  [ERROR] ${error}`
    expect(outputErrors(stderr, 'Error: 0 findings\nError estimates')).toEqual([error])
    const html = renderToStaticMarkup(<ToolOutput stdout="FF: amber  (explicit selection)" stderr={stderr} />)
    const summary = html.split('Force field selection and coverage')[0]
    expect(summary.match(/Errors \/ validation failures|OpenMM particle count differs from the final topology/g))
      .toEqual(['Errors / validation failures', 'OpenMM particle count differs from the final topology'])
  })

  it('keeps coverage warnings from stderr summaries after the normal notice limit', () => {
    const selections = Array.from({ length: 20 }, (_, i) => `FF: selection ${i}`).join('\n')
    const warning = 'WARNING: FF coverage: OpenMM could not parameterize the requested topology.'
    const summary = `  [WARNING] ${warning}\r\n`
    const notices = forceFieldNotices(selections, `\x1b[33m!!! WARNING !!! ${warning}\x1b[0m\r\n${summary}`)
    expect(notices.warning).toBe(true)
    expect(notices.lines).toHaveLength(17)
    expect(notices.lines.at(-1)).toBe(warning)
    expect(forceFieldNotices('', summary)).toEqual({ lines: [warning], warning: true })
  })

  it('shows topology and bundle messages without inventing coverage or joining streams', () => {
    const top = 'Using force field: amber19sb'
    const bundle = 'FF bundle: amber14-all includes ff14SB, DNA.OL15, RNA.OL3 and Lipid17'
    const selection = 'FF: amber14  (explicit selection)'
    expect(forceFieldNotices(`${top}\n${selection}\n  → amber14-all.xml\n${bundle}\n${selection}`,
      '→ unrelated')).toEqual({ lines: [top, selection, '→ amber14-all.xml', bundle], warning: false })
  })

  it('distinguishes selected XMLs from actual coverage and retains exclusions after fallback', () => {
    const selection = 'FF: amber+lipid  (Amber14-all for Lipid17; lipid: POPC)'
    const warning = 'WARNING: FF coverage: excluded 2 residues from minimization (lipid: POPC)'
    const coverage = 'FF coverage: OpenMM system built for 5 residues and 84 particles (protein: ALA)'
    const stdout = `${selection}\n  → amber14-all.xml\n${warning}\n${coverage}`
    expect(forceFieldNotices(stdout, `!!! WARNING !!! ${warning}`)).toEqual({
      lines: [selection, '→ amber14-all.xml', warning, coverage], warning: true,
    })
    expect(forceFieldNotices('→ unrelated\nWARNING: other').lines).toEqual([])
    const html = renderToStaticMarkup(<ToolOutput stdout={stdout} stderr="" />)
    expect(html).toContain('Force field selection and coverage')
    expect(html.indexOf(warning)).toBeLessThan(html.indexOf('Output &amp; diagnostics'))
  })
  it('puts actual errors above warnings and highlights only error lines', () => {
    const error = 'ERROR: W/ASP28: N–CA–C bond angle = 79.1°; allowed range: 95–125°.'
    const stdout = `WARNING: experimental profile\n${error}`
    const stderr = `!!! ERROR !!! ${error}\n[ERROR] ${error}`
    expect(outputErrors(stdout, stderr)).toEqual([error])
    const html = renderToStaticMarkup(<ToolOutput stdout={stdout} stderr={stderr} />)
    expect(html).toContain('Errors / validation failures')
    expect(html.indexOf('Errors / validation failures')).toBeLessThan(html.indexOf('Output &amp; diagnostics'))
    expect(html).toContain('data-severity="error"')
    expect(html).toContain('data-severity="warning"')
    expect(outputErrors('ERROR: 0 findings', 'WARNING: experimental')).toEqual([])
  })
  it('surfaces historical explicit diffusion rejection without recalculating science', () => {
    const text = 'WARNING: Diffusion candidate was published but failed independent DVBFixer validation.'
    expect(outputErrors(text)).toEqual([text])
    expect(outputErrors('WARNING: input has 7 findings')).toEqual([])
  })
  it('prominently displays and deduplicates explicit Python anchor notices', () => {
    const notice = 'Observed anchor H:82A coordinates modified: backbone RMSD 0.4 Å; Cα displacement 0.3 Å; maximum heavy displacement 0.8 Å.'
    const stdout = `WARNING: ${notice}\nWARNING: ${notice}`
    expect(anchorRefinementNotices(stdout, `1. ${notice}`)).toEqual([notice])
    const markup = renderToStaticMarkup(<ToolOutput stdout={stdout} stderr="" />)
    expect(markup).toContain('role="alert"')
    expect(markup).toContain('Observed-coordinate diagnostics')
    expect(markup.indexOf(notice)).toBeLessThan(markup.indexOf('Output &amp; diagnostics'))
    expect(renderToStaticMarkup(<ToolOutput stdout="Clean geometry; no minimization" stderr="" />)).not.toContain('role="alert"')
  })
  it('shows diagnostic stderr as neutral, scrollable report content', () => {
    const markup = renderToStaticMarkup(<ToolOutput stdout="Prepared structure" stderr="Diagnose: 0 errors, 2 warnings" />)
    expect(markup).toContain('Output &amp; diagnostics')
    expect(markup).toContain('Diagnose: 0 errors, 2 warnings')
    expect(markup).toContain('Diagnostics &amp; messages (stderr)')
    expect(markup).toContain('aria-label="Run log"')
    expect(markup).toContain('tabindex="0"')
    expect(markup).toContain('overflow:auto')
    expect(markup).not.toContain('#fff5f5')
    expect(markup).not.toContain('role="alert"')
  })

  it('does not hide real error text or interpret log content as HTML', () => {
    const markup = renderToStaticMarkup(<ToolOutput stdout="" stderr={'ERROR: failed\n<script>alert(1)</script>'} />)
    expect(markup).toContain('ERROR: failed')
    expect(markup).toContain('&lt;script&gt;')
    expect(markup).not.toContain('<script>')
  })

  it('offers full-log navigation only when logs are available', () => {
    const markup = renderToStaticMarkup(<ToolOutput stdout="Report" stderr="" onOpenLog={vi.fn()} />)
    expect(markup).toContain('Open in Text Files')
    expect(renderToStaticMarkup(<ToolOutput stdout="Report" stderr="" />)).not.toContain('Open in Text Files')
  })

  it('explains an empty run instead of hiding the output block', () => {
    const markup = renderToStaticMarkup(<ToolOutput stdout="" stderr="" />)
    expect(markup).toContain('This run produced no report file.')
    expect(markup).toContain('This run produced no console output.')
  })

  it('previews an output report even when both process streams are empty', () => {
    const markup = renderToStaticMarkup(<ToolOutput stdout="" stderr="" onOpenFile={vi.fn()}
      reports={[{ file: 'runs/diagnose/input_diagnose.txt', text: 'Summary: 2 warnings, 0 errors', truncated: true }]} />)
    expect(markup).toContain('Report · input_diagnose.txt')
    expect(markup).toContain('Summary: 2 warnings, 0 errors')
    expect(markup).toContain('Open in Text Files')
    expect(markup).toContain('Preview shortened')
  })

  it('keeps the report link when its preview could not be loaded', () => {
    const markup = renderToStaticMarkup(<ToolOutput stdout="" stderr="" onOpenFile={vi.fn()}
      reports={[{ file: 'diagnose.json', text: '', truncated: false, error: 'HTTP 404' }]} />)
    expect(markup).toContain('Preview unavailable: HTTP 404')
    expect(markup).toContain('Open in Text Files')
  })

  it('renders the diagnostic report and run log in two independent scroll regions', () => {
    const markup = renderToStaticMarkup(<ToolOutput stdout="Saved file" stderr="Diagnostic messages"
      reports={[{ file: 'diagnose.txt', text: 'Report body', truncated: false }]} />)
    const report = markup.indexOf('Report · diagnose.txt')
    const diagnostics = markup.indexOf('Diagnostics &amp; messages (stderr)')
    expect(report).toBeGreaterThan(-1)
    expect(diagnostics).toBeGreaterThan(report)
    expect(markup.indexOf('Standard output')).toBeGreaterThan(report)
    expect(markup).toContain('aria-label="Diagnostic report"')
    expect(markup).toContain('aria-label="Run log"')
    expect(markup.match(/role="region"/g)).toHaveLength(2)
    expect(markup.match(/tabindex="0"/g)).toHaveLength(2)
    expect(markup.slice(report, diagnostics)).toContain('aria-label="Run log"')
  })

  it('does not offer a nonexistent file for an inline naming response', () => {
    const markup = renderToStaticMarkup(<ToolOutput stdout="" stderr="" onOpenFile={vi.fn()}
      reports={[{ file: 'Naming conversion', text: '{"changedAtoms":1}', inline: true, truncated: false }]} />)
    expect(markup).toContain('changedAtoms')
    expect(markup).not.toContain('Open in Text Files')
    const withOutput = renderToStaticMarkup(<ToolOutput stdout="" stderr="" onOpenFile={vi.fn()}
      outputFile="runs/named.pdb" reports={[{ file: 'Naming conversion', text: '{}', inline: true, truncated: false }]} />)
    expect(withOutput.match(/Open in Text Files/g)).toHaveLength(1)
  })
})
