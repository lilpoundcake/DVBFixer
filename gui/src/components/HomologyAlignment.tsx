import { createContext, memo, useContext, useLayoutEffect, useRef, useState, type MouseEvent, type ReactNode, type RefObject } from 'react'
import { flushSync } from 'react-dom'
import { Box, Tooltip, Typography } from '@mui/material'
import { residueClass, RESIDUE_CLASS_COLORS } from '../lib/residue-codes'
import { ALIGNMENT_LABEL_WIDTH, alignmentCellSx, alignmentSelectionSx, visibleColumns } from '../ui/alignment'

const CELL = alignmentCellSx.width

const Columns = createContext({ start: 0, end: Infinity })
const emptyRange = { start: 0, end: 0 }

export function HomologyAlignmentViewport({ length, children }: { length: number; children: ReactNode }) {
  const ref = useRef<HTMLDivElement>(null)
  const [range, setRange] = useState(() => visibleColumns(0, 1024, length))
  useLayoutEffect(() => {
    const node = ref.current!
    const read = () => visibleColumns(node.scrollLeft, node.clientWidth, length)
    let current = read()
    setRange(old => old.start === current.start && old.end === current.end ? old : current)
    const update = () => {
      const next = read()
      if (current.start === next.start && current.end === next.end) return
      // A scrollbar jump can exhaust the overscan in one event. Commit that
      // window before the next paint, leaving small scrolls asynchronous.
      const jump = next.start >= current.end || next.end <= current.start
      current = next
      if (jump) flushSync(() => setRange(next))
      else setRange(next)
    }
    const observer = new ResizeObserver(update)
    observer.observe(node)
    node.addEventListener('scroll', update)
    return () => {
      observer.disconnect()
      node.removeEventListener('scroll', update)
    }
  }, [length])
  return <Box ref={ref} data-alignment-viewport sx={{
    overflowX: 'auto', overflowY: 'hidden', scrollPaddingLeft: `${ALIGNMENT_LABEL_WIDTH}px`,
    fontFamily: 'ui-monospace, "Cascadia Mono", monospace', userSelect: 'none',
  }}>
    <Columns.Provider value={range}>{children}</Columns.Provider>
  </Box>
}

// Labels and strip dimensions stay in flow. This lets the browser measure
// actual row heights, including wrapped actions, without estimated offsets.
export function HomologyAlignmentRow({ index, scrollRoot, children }: {
  index: number
  scrollRoot: RefObject<HTMLDivElement | null>
  children: ReactNode
}) {
  const ref = useRef<HTMLDivElement>(null)
  const [visible, setVisible] = useState(index < 12)
  const [hasFocus, setHasFocus] = useState(false)
  const range = useContext(Columns)
  useLayoutEffect(() => {
    const node = ref.current!
    const observer = new IntersectionObserver(([entry]) => setVisible(entry.isIntersecting), {
      root: scrollRoot.current, rootMargin: '320px 0px',
    })
    observer.observe(node)
    return () => observer.disconnect()
  }, [scrollRoot])
  return <Box ref={ref} sx={{ mb: 1.5 }} onFocus={() => setHasFocus(true)}
    onBlur={event => {
      if (!event.currentTarget.contains(event.relatedTarget)) setHasFocus(false)
    }}>
    <Columns.Provider value={visible || hasFocus ? range : emptyRange}>{children}</Columns.Provider>
  </Box>
}

// Keep the changing selection counts and action callbacks outside the memoized strip.
const Marks = memo(function Marks({ sequence }: { sequence: string }) {
  const { start, end } = useContext(Columns)
  return <Box style={{ width: sequence.length * CELL, paddingLeft: Math.min(start, sequence.length) * CELL }} sx={{
    display: 'flex', boxSizing: 'border-box', height: 13, flexShrink: 0,
    '& > span': {
      width: alignmentCellSx.width, height: 13, display: 'flex', alignItems: 'center',
      justifyContent: 'center', lineHeight: 1, fontSize: 9, fontWeight: 400, color: 'text.secondary',
    },
    '& > span.match': { fontWeight: 800, color: 'primary.main' },
  }}>
    {Array.from(sequence.slice(start, end), (mark, index) =>
      <span key={start + index} className={mark === '*' ? 'match' : undefined}>{mark}</span>)}
  </Box>
})

export function HomologyAlignmentAnnotation({ label, sequence }: { label: ReactNode; sequence: string }) {
  return <Box sx={{ display: 'flex', alignItems: 'center', minWidth: 'max-content', mb: 0.15 }}>
    <Box sx={{ position: 'sticky', left: 0, zIndex: 3, bgcolor: 'background.paper', width: ALIGNMENT_LABEL_WIDTH, flexShrink: 0, px: 1, overflow: 'hidden' }}>
      <Typography variant="caption" color="text.secondary">{label}</Typography>
    </Box>
    <Marks sequence={sequence} />
  </Box>
}

interface CellProps {
  column: number
  character: string
  title: string
  comparison?: string
  selected: boolean
  inspecting: boolean
  overlap: boolean
  anchor: boolean
  template: boolean
}

const Cell = memo(function Cell({ column, character, title, comparison, selected, inspecting, overlap, anchor, template }: CellProps) {
  const gap = character === '-'
  return <Tooltip title={title}>
    <Box component="button" data-column={column} style={{ position: 'absolute', left: column * CELL, top: 0 }}
      aria-pressed={template && !gap ? selected : undefined}
      sx={{
        ...alignmentCellSx,
        borderBottom: comparison === '×' ? '2px solid #ef5350' : anchor ? '2px solid #4a76c4' : '2px solid transparent',
        bgcolor: gap ? 'grey.100' : '#fff',
        color: gap ? '#9e9e9e' : RESIDUE_CLASS_COLORS[residueClass(character)],
        ...alignmentSelectionSx(selected, inspecting, overlap),
        fontWeight: template && comparison === '*' ? 800 : comparison === '×' ? 600 : 500,
        cursor: gap ? 'default' : 'pointer',
      }}>{character}</Box>
  </Tooltip>
})

interface RowProps {
  sequence: string
  reference: string
  comparison: string
  label: string
  template: boolean
  selected: ReadonlySet<number>
  inspecting: ReadonlySet<number>
  overlaps: ReadonlyMap<number, string>
  anchor?: number
  onBegin: (column: number, event: MouseEvent) => void
  onDrag: (column: number) => void
}

// Delegate to the row so memoized buttons never retain an old mask or drag callback.
// Each button contains only its residue text. MUI tooltip popups also bubble through
// the React tree, so ignore targets without a column.
export function HomologyAlignmentResidues({ sequence, reference, comparison, label, template,
  selected, inspecting, overlaps, anchor, onBegin, onDrag }: RowProps) {
  const { start, end } = useContext(Columns)
  const [focused, setFocused] = useState<number | null>(null)
  const columns = Array.from({ length: Math.max(0, Math.min(end, sequence.length) - start) }, (_, i) => start + i)
  // Keep the focused DOM node alive even when scrolling by mouse or trackpad.
  if (focused !== null && focused < sequence.length) {
    if (focused < start) columns.unshift(focused)
    else if (focused >= end) columns.push(focused)
  }
  const begin = (event: MouseEvent) => {
    const column = (event.target as HTMLElement).dataset?.column
    if (column === undefined) return
    if (event.type === 'mousedown') event.preventDefault()
    onBegin(Number(column), event)
  }
  return <Box style={{ width: sequence.length * CELL }}
    sx={{ position: 'relative', flexShrink: 0, height: alignmentCellSx.height }} onMouseDown={begin}
    onFocus={event => {
      const target = event.target as HTMLElement
      if (target.dataset.column === undefined) return
      setFocused(Number(target.dataset.column))
      target.scrollIntoView({ block: 'nearest', inline: 'nearest' })
    }}
    onBlur={() => setFocused(null)}
    onKeyDown={event => {
      if (event.key !== 'Tab' || focused === null) return
      const next = focused + (event.shiftKey ? -1 : 1)
      if (next < 0 || next >= sequence.length || (next >= start && next < end)) return
      // Tab from a pinned, offscreen residue must visit its actual neighbor.
      event.preventDefault()
      const strip = event.currentTarget
      flushSync(() => setFocused(next))
      strip.querySelector<HTMLButtonElement>(`button[data-column="${next}"]`)?.focus()
    }}
    onClick={event => { if (event.detail === 0) begin(event) }}
    onMouseOver={event => {
      const column = (event.target as HTMLElement).dataset?.column
      if (column !== undefined && (event.buttons & 1)) onDrag(Number(column))
    }}>
    {columns.map(column => {
      const character = sequence[column]
      const overlap = overlaps.has(column)
      const detail = overlap ? ` · Priority: ${overlaps.get(column)}`
        : selected.has(column) && reference[column] === '-' ? ' · Target gap' : ''
      return <Cell key={column} column={column} character={character} template={template}
        title={`${label} · column ${column + 1}${detail}`} comparison={template ? comparison[column] : undefined}
        selected={selected.has(column)} inspecting={inspecting.has(column)} overlap={overlap} anchor={anchor === column} />
    })}
  </Box>
}
