import { renderToStaticMarkup } from 'react-dom/server'
import { describe, expect, it, vi } from 'vitest'
import { visibleColumns } from '../ui/alignment'
import { HomologyAlignmentAnnotation, HomologyAlignmentResidues, HomologyAlignmentRow, HomologyAlignmentViewport } from './HomologyAlignment'

const row = {
  sequence: 'A-CD', reference: 'AG-E', comparison: '*  ×', label: 'test.pdb · d',
  selected: new Set([0, 2]), inspecting: new Set([0, 3]), overlaps: new Map([[0, 'test.pdb · D']]),
  onBegin: vi.fn(), onDrag: vi.fn(),
}

describe('Homology alignment strips', () => {
  it('covers partial cells and clamps overscroll, hidden panels and shorter edits', () => {
    expect(visibleColumns(0, 0, 0)).toEqual({ start: 0, end: 0 })
    expect(visibleColumns(-100, 960, 8)).toEqual({ start: 0, end: 8 })
    expect(visibleColumns(10000, 960, 32)).toEqual({ start: 0, end: 32 })
    for (const width of [0, 270, 271, 960, 1400]) {
      for (const left of [0, 255.5, 256, 4095, 9600]) {
        const { start, end } = visibleColumns(left, width, 600)
        const span = Math.max(16, width - 270)
        const offset = Math.min(left, 9600 - span)
        expect(start).toBeLessThanOrEqual(Math.floor(offset / 16))
        expect(end).toBeGreaterThanOrEqual(Math.ceil((offset + span) / 16))
        expect(end - start).toBeLessThanOrEqual(Math.ceil(span / 16) + 64)
        expect(end).toBeLessThanOrEqual(600)
      }
    }
  })

  it('bounds the initial DOM while preserving the full scroll width and short rows', () => {
    const html = renderToStaticMarkup(<HomologyAlignmentViewport length={600}>
      <HomologyAlignmentAnnotation label="consensus" sequence={'*'.repeat(600)} />
      <HomologyAlignmentResidues {...row} template sequence={'A'.repeat(600)} />
      <HomologyAlignmentResidues {...row} template={false} />
    </HomologyAlignmentViewport>)
    const { end } = visibleColumns(0, 1024, 600)
    expect(html.match(/data-column=/g)).toHaveLength(end + 4)
    expect(html.match(/class="match"/g)).toHaveLength(end)
    expect(html.match(/width:9600px/g)).toHaveLength(2)
    expect(html).not.toContain('data-column="599"')
  })

  it('keeps distant row labels and dimensions without mounting their cells before observation', () => {
    const html = renderToStaticMarkup(<HomologyAlignmentRow index={99} scrollRoot={{ current: null }}>
      <HomologyAlignmentAnnotation label="template 100" sequence="*  ×" />
      <HomologyAlignmentResidues {...row} template />
    </HomologyAlignmentRow>)
    expect(html).toContain('template 100')
    expect(html.match(/width:64px/g)).toHaveLength(2)
    expect(html).not.toContain('data-column=')
    expect(html).not.toContain('class="match"')
  })

  it('retains one keyboard button per visible column and distinguishes masks, gaps and 3D inspection', () => {
    const html = renderToStaticMarkup(<HomologyAlignmentResidues {...row} template anchor={1} />)
    const buttons = html.match(/<button[^>]*>[^<]*<\/button>/g)!
    expect(buttons).toHaveLength(4)
    expect(buttons[0]).toContain('aria-label="test.pdb · d · column 1 · Priority: test.pdb · D"')
    expect(buttons[0]).toContain('aria-pressed="true"')
    expect(buttons[1]).toContain('data-column="1"')
    expect(buttons[1]).not.toContain('aria-pressed')
    expect(buttons[2]).toContain('column 3 · Target gap')
    expect(buttons[3]).toContain('aria-pressed="false"')
    for (const style of ['#ede9fe', '#dbeafe', 'repeating-linear-gradient', '#4a76c4', '#ef5350', ':focus-visible', ':hover']) {
      expect(html).toContain(style)
    }
  })

  it('keeps target buttons unpressed and preserves empty annotation columns', () => {
    const html = renderToStaticMarkup(<HomologyAlignmentResidues {...row} template={false}
      selected={new Set()} overlaps={new Map()} inspecting={new Set()} />)
    expect(html).not.toContain('aria-pressed')
    expect(html).toContain('data-column="3"')
    const marks = renderToStaticMarkup(<HomologyAlignmentAnnotation label="consensus" sequence="*  ×" />)
    expect(marks).toContain('<span class="match">*</span><span> </span><span> </span><span>×</span>')
  })
})
