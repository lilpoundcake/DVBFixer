import { memo, type MouseEvent, type ReactNode } from 'react'
import { Box, Tooltip, Typography } from '@mui/material'
import { residueClass, RESIDUE_CLASS_COLORS } from '../lib/residue-codes'
import { ALIGNMENT_LABEL_WIDTH, alignmentCellSx, alignmentSelectionSx } from '../ui/alignment'

// Keep the changing selection counts and action callbacks outside the memoized strip.
const Marks = memo(function Marks({ sequence }: { sequence: string }) {
  return <Box sx={{
    display: 'flex',
    '& > span': {
      width: alignmentCellSx.width, height: 13, display: 'flex', alignItems: 'center',
      justifyContent: 'center', lineHeight: 1, fontSize: 9, fontWeight: 400, color: 'text.secondary',
    },
    '& > span.match': { fontWeight: 800, color: 'primary.main' },
  }}>
    {Array.from(sequence, (mark, column) =>
      <span key={column} className={mark === '*' ? 'match' : undefined}>{mark}</span>)}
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
    <Box component="button" data-column={column} aria-pressed={template && !gap ? selected : undefined}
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
  const begin = (event: MouseEvent) => {
    const column = (event.target as HTMLElement).dataset?.column
    if (column === undefined) return
    if (event.type === 'mousedown') event.preventDefault()
    onBegin(Number(column), event)
  }
  return <Box sx={{ display: 'flex' }} onMouseDown={begin}
    onClick={event => { if (event.detail === 0) begin(event) }}
    onMouseOver={event => {
      const column = (event.target as HTMLElement).dataset?.column
      if (column !== undefined && (event.buttons & 1)) onDrag(Number(column))
    }}>
    {Array.from(sequence, (character, column) => {
      const overlap = overlaps.has(column)
      const detail = overlap ? ` · Priority: ${overlaps.get(column)}`
        : selected.has(column) && reference[column] === '-' ? ' · Target gap' : ''
      return <Cell key={column} column={column} character={character} template={template}
        title={`${label} · column ${column + 1}${detail}`} comparison={template ? comparison[column] : undefined}
        selected={selected.has(column)} inspecting={inspecting.has(column)} overlap={overlap} anchor={anchor === column} />
    })}
  </Box>
}
