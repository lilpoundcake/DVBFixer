export const ALIGNMENT_LABEL_WIDTH = 270

/** Keep whole row actions inside the sticky label, never over comparison cells. */
export const alignmentRowActionsSx = {
  display: 'flex', alignItems: 'center', flexWrap: 'wrap', gap: 0.5, maxWidth: '100%',
} as const

/** Scientific residue cells keep their grid geometry, not toolbar-button sizing. */
export const alignmentCellSx = {
  width: 16, height: 22, p: 0, border: 0, boxSizing: 'border-box', flexShrink: 0,
  fontFamily: 'inherit', fontSize: 12, outline: 'none',
  '&:focus-visible': {
    outline: '2px solid #263f78', outlineOffset: -2,
  },
} as const

// Half-open, in original alignment coordinates. Round the overscan to blocks
// so scrolling a few pixels doesn't rebuild the strips on every event.
export function visibleColumns(left: number, width: number, length: number) {
  const cell = alignmentCellSx.width
  const block = 16
  const available = Math.max(cell, width - ALIGNMENT_LABEL_WIDTH)
  const offset = Math.max(0, Math.min(left, length * cell - available))
  const blockWidth = cell * block
  return {
    start: Math.max(0, (Math.floor(offset / blockWidth) - 1) * block),
    end: Math.min(length, (Math.ceil((offset + available) / blockWidth) + 1) * block),
  }
}

export function alignmentSelectionSx(selected: boolean, inspecting: boolean, overlap = false) {
  return {
    ...(selected ? { bgcolor: '#dbeafe', boxShadow: 'inset 0 2px #60a5fa' } : {}),
    ...(overlap ? { backgroundImage: 'repeating-linear-gradient(135deg,transparent 0 4px,#64748b30 4px 6px)' } : {}),
    ...(inspecting && !selected ? { bgcolor: '#ede9fe' } : {}),
    '&:hover': { outline: '1px solid #60a5fa', outlineOffset: -1 },
  } as const
}
