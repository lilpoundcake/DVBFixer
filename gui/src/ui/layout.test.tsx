import { renderToStaticMarkup } from 'react-dom/server'
import { ThemeProvider } from '@mui/material/styles'
import Button from '@mui/material/Button'
import IconButton from '@mui/material/IconButton'
import TextField from '@mui/material/TextField'
import Box from '@mui/material/Box'
import AddIcon from '@mui/icons-material/Add'
import { describe, expect, it } from 'vitest'
import { theme } from '../theme'
import { UI, actionGroupSx, commandActionGroupSx, commandInputSx, compactIconButtonSx, formActionRowSx, formStackSx, inspectionTableSx, labelledFieldRowsSx, panelToolbarSx, primaryActionSx, sequenceRecordRowSx, workflowContentSx, workflowControlSx, workflowStageSx, workflowToolbarSx, workspaceRunColors, workspaceRowColors } from './layout'

describe('shared GUI control geometry', () => {
  it('separates repeated floating-label fields without wasting width on sequence lengths', () => {
    expect(labelledFieldRowsSx).toMatchObject({ flexDirection: 'column', gap: 1.5 })
    expect(sequenceRecordRowSx).toEqual({ display: 'grid', gridTemplateColumns: '28px minmax(0, 1fr) max-content', gap: 1, alignItems: 'center' })
  })
  it('reserves the same floating-label clearance for fields and field rows after any content block', () => {
    expect(workflowStageSx).toBe(formStackSx)
    expect(formStackSx['& > .MuiFormControl-root:has(> .MuiInputLabel-root), & > :has(> .MuiFormControl-root > .MuiInputLabel-root)']).toEqual({
      marginTop: 'calc(8px - var(--ui-label-clearance, 0px))',
    })
    const toolbar = panelToolbarSx['&:has(.MuiInputLabel-root)']
    expect(toolbar['--ui-label-clearance']).toBe(`${UI.floatingLabelOutset}px`)
    expect(toolbar.py * 8).toBe(UI.floatingLabelOutset)
    expect(toolbar.rowGap * 8).toBe(UI.floatingLabelOutset + UI.contentGap)
    expect(labelledFieldRowsSx.gap * 8).toBe(UI.floatingLabelOutset + UI.contentGap)
  })
  it('compacts controls while preserving text sizes', () => {
    expect(theme.typography.body2.fontSize).toBe('0.75rem')
    expect(theme.typography.caption.fontSize).toBe('0.7rem')
    expect(theme.components?.MuiButton?.styleOverrides?.root).toMatchObject({ fontSize: '0.75rem', height: 28 })
    expect(theme.components?.MuiInputBase?.styleOverrides?.root).toMatchObject({ fontSize: '0.75rem' })
    expect(UI.toolbarMinHeight).toBe(36)
  })
  it('separates run headers from nested file stripes without borrowing selection colors', () => {
    expect(workspaceRunColors[0].header).not.toBe(workspaceRunColors[1].header)
    for (const band of workspaceRunColors) {
      expect(band.files[0]).not.toBe(band.files[1])
      expect(band.files).not.toContain(band.header)
      expect(band.header).not.toBe(workspaceRowColors.selected)
      expect(band.files).not.toContain(workspaceRowColors.selected)
    }
  })
  it('shares Interactions row density, alternating backgrounds and distinct selection styling', () => {
    expect(inspectionTableSx['& > thead > tr > th, & > tbody > tr > td']).toMatchObject({ px: 1, py: 0.5, fontSize: '0.75rem', lineHeight: '18px' })
    const row = inspectionTableSx['& > tbody > tr']
    expect(row.height).toBe(28)
    expect(row.bgcolor).toBe('#ffffff')
    expect(row['&:nth-of-type(even)'].bgcolor).toBe('#f8fafc')
    expect(inspectionTableSx['& > thead > tr > th, & > tbody > tr > td']).not.toHaveProperty('bgcolor')
    expect(inspectionTableSx['& > thead > tr > th:not(:last-child), & > tbody > tr > td:not(:last-child)']).toEqual({
      borderRight: '1px solid', borderRightColor: 'rgba(29,50,97,0.07)',
    })
    expect(inspectionTableSx['& > thead > tr > th']).toMatchObject({ textAlign: 'left', bgcolor: '#e2e8f0' })
    expect(row['&.MuiTableRow-hover:hover'].bgcolor).toBe('#eff6ff')
    expect(row['&.Mui-selected'].bgcolor).toBe('#dbeafe')
    expect(row['&.Mui-selected:hover'].bgcolor).toBe('#bfdbfe')
    expect(inspectionTableSx['& > tbody > tr > td.MuiTableCell-paddingCheckbox'].py).toBe(0)
  })
  it('uses one height for buttons, icon buttons, toggles and input controls', () => {
    expect(theme.components?.MuiButton?.styleOverrides?.root).toMatchObject({ height: UI.controlHeight, minHeight: UI.controlHeight })
    expect(theme.components?.MuiIconButton?.styleOverrides?.root).toMatchObject({ width: UI.controlHeight, height: UI.controlHeight })
    expect(theme.components?.MuiToggleButton?.styleOverrides?.root).toMatchObject({ height: UI.controlHeight })
    expect(theme.components?.MuiOutlinedInput?.styleOverrides?.root).toMatchObject({ '&:not(.MuiInputBase-multiline)': { height: UI.controlHeight } })
    expect(theme.components?.MuiInputLabel?.styleOverrides?.sizeSmall).toMatchObject({
      transform: 'translate(14px, 4px) scale(1)',
      '&.MuiInputLabel-shrink': { transform: 'translate(14px, -8px) scale(0.75)' },
    })
  })

  it('separates outlined buttons and toggle states from the toolbar surface', () => {
    expect(theme.palette.background.paper).not.toBe('#ffffff')
    expect(theme.components?.MuiButton?.styleOverrides?.outlined).toMatchObject({
      backgroundColor: '#ffffff',
      '&:hover': { backgroundColor: '#f7f9fc' },
      '&.Mui-disabled': { backgroundColor: '#f7f8fa' },
    })
    expect(theme.components?.MuiToggleButton?.styleOverrides?.root).toMatchObject({
      backgroundColor: '#ffffff',
      '&.Mui-selected': { backgroundColor: '#dce5f4', color: theme.palette.primary.main },
      '&.Mui-selected:hover': { backgroundColor: '#cedcf0' },
      '&.Mui-disabled': { backgroundColor: '#f7f8fa' },
    })
    expect(theme.components?.MuiOutlinedInput?.styleOverrides?.root).toMatchObject({
      backgroundColor: '#ffffff',
      '&.Mui-disabled': { backgroundColor: '#f7f8fa' },
    })
    expect(workflowToolbarSx.bgcolor).toBe('#ffffff')
    expect(panelToolbarSx.bgcolor).toBe('background.paper')
    expect(panelToolbarSx.py * 8).toBeGreaterThanOrEqual(4)
  })

  it('keeps workflow actions 144×28 and dense row actions explicitly 24×24', () => {
    expect(primaryActionSx).toMatchObject({ width: 144, height: 28 })
    expect(workflowToolbarSx).not.toHaveProperty('& .MuiButton-root')
    expect(compactIconButtonSx).toMatchObject({ width: 24, height: 24, minWidth: 24 })
  })

  it('shares compact workflow insets without stacking tab, stage and toolbar whitespace', () => {
    expect(workflowContentSx).toMatchObject({ px: 1, py: 0.5, minHeight: 0, overflow: 'auto' })
    expect(workflowStageSx).toMatchObject({ display: 'flex', flexDirection: 'column', gap: 0.5 })
    expect(workflowToolbarSx).toMatchObject({ px: 0, py: 0.5, minHeight: 36 })
    // 4 px content inset + 4 px toolbar inset above; 4 px toolbar + 4 px gap below.
    expect((workflowContentSx.py + workflowToolbarSx.py) * 8).toBe(8)
    expect((workflowToolbarSx.py + workflowStageSx.gap) * 8).toBe(8)
  })

  it('lets command inputs yield width before wrapping the right-aligned action group', () => {
    expect(commandInputSx).toMatchObject({ flex: '1 1 160px', minWidth: 'min(160px, 100%)', maxWidth: '100%' })
    expect(commandActionGroupSx).toMatchObject({ ml: 'auto', flexShrink: 0, maxWidth: '100%', justifyContent: 'flex-end', flexWrap: 'wrap' })
    expect(primaryActionSx.width).toBe(144)
  })

  it('lets workflow fields yield width while reserving 144 px for primary actions', () => {
    expect(workflowControlSx).toMatchObject({ flex: '1 1 120px', minWidth: 'min(120px, 100%)', maxWidth: 160 })
    expect(primaryActionSx).toMatchObject({ width: 144, height: 28 })
    expect(theme.components?.MuiButton?.styleOverrides?.root).toMatchObject({ minWidth: 80, height: 28 })
    // Three short fields, one main action and the Model row's three 8 px gaps.
    expect(3 * 120 + primaryActionSx.width + 3 * 8).toBeLessThanOrEqual(560)
  })

  it('wraps toolbars and action groups rather than shifting controls with transforms', () => {
    expect(panelToolbarSx).toMatchObject({ alignItems: 'center', flexWrap: 'wrap', gap: 0.5, px: 1, minHeight: 36, py: 0.5 })
    expect(panelToolbarSx['&:has(.MuiInputLabel-root)']).toEqual({ '--ui-label-clearance': '8px', py: 1, rowGap: 1.5, minHeight: 44 })
    expect(workflowToolbarSx['&:has(.MuiInputLabel-root)']).toBe(panelToolbarSx['&:has(.MuiInputLabel-root)'])
    expect(actionGroupSx).toMatchObject({ ml: 'auto', alignItems: 'center', flexWrap: 'wrap' })
    expect(formActionRowSx).toMatchObject({ alignItems: 'flex-start', gap: 1 })
    expect(formActionRowSx).not.toHaveProperty('transform')
  })

  it('renders labelled and disabled controls with shared sizing and visible keyboard focus', () => {
    const markup = renderToStaticMarkup(<ThemeProvider theme={theme}>
      <Box sx={panelToolbarSx}>
        <TextField label="Input structure" value="" onChange={() => {}} />
        <Button variant="contained" startIcon={<AddIcon />}>Import files</Button>
        <IconButton aria-label="Add workspace" disabled><AddIcon /></IconButton>
      </Box>
    </ThemeProvider>)
    expect(markup).toContain('height:28px')
    expect(markup).toContain('aria-label="Add workspace"')
    expect(markup).toContain('disabled=""')
    expect(markup).toContain('Mui-focusVisible')
    expect(markup).toContain('outline-offset:2px')
    expect(markup).toContain('Input structure')
  })
})
