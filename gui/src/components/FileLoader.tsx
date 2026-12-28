import { useCallback, useRef } from 'react'
import Button from '@mui/material/Button'

import UploadFileIcon from '@mui/icons-material/UploadFile'
import { useStructureStore } from '../stores/structureStore'
import { useSelectionStore } from '../stores/selectionStore'
import { useWorkspaceStore, workspaceLoadGuard } from '../stores/workspaceStore'
import { structureMetaFromArtifact } from '../lib/workspace-metadata'
import { useCapabilities } from '../hooks/useRestricted'
import { useWorkspaceImportStore } from '../stores/workspaceImportStore'

function detectFormat(filename: string): 'pdb' | 'mmcif' {
  const lower = filename.toLowerCase()
  if (lower.endsWith('.cif') || lower.endsWith('.mmcif')) return 'mmcif'
  return 'pdb'
}

export function FileLoader() { // @dsp obj-a1000005
  const restricted = !useCapabilities().attachments
  const inputRef = useRef<HTMLInputElement>(null)
  const plugin = useStructureStore((s) => s.plugin)
  const secondaryPlugin = useStructureStore((s) => s.secondaryPlugin)
  const loadTargetSlot = useStructureStore((s) => s.loadTargetSlot)
  const setFileName = useStructureStore((s) => s.setFileName)
  const setSecondaryFileName = useStructureStore((s) => s.setSecondaryFileName)
  const setLoading = useStructureStore((s) => s.setLoading)
  const setMeta = useStructureStore((s) => s.setMeta)
  const setError = useStructureStore((s) => s.setError)
  const clearSelection = useSelectionStore((s) => s.clearSelection)
  const activeWorkspace = useWorkspaceStore((s) => s.active)
  const importing = useWorkspaceImportStore(s => s.importing)
  const updateWorkspace = useWorkspaceStore((s) => s.update)

  const loadFile = useCallback(async (file: File) => {
    const targetPlugin = loadTargetSlot === 'secondary' ? secondaryPlugin : plugin
    if (!targetPlugin) {
      setError(
        loadTargetSlot === 'secondary'
          ? 'Open a "3D Structure (B)" tab first'
          : 'Viewer not initialized yet'
      )
      return
    }

    setLoading(true)
    setError(null)

    try {
      if (!activeWorkspace) throw new Error('Create or select a workspace before importing files')
      const current = workspaceLoadGuard(activeWorkspace.id)
      const { artifacts: [artifact] } = await useWorkspaceImportStore.getState().runBatch([file])
      if (!artifact || !current()) return
      // Local imports are stored unchanged. Only open them after registration succeeds.
      const text = await file.text()
      if (!current()) return
      if (loadTargetSlot === 'primary') clearSelection()
      const format = detectFormat(artifact.file)

      await targetPlugin.clear()
      if (!current()) return
      const data = await targetPlugin.builders.data.rawData({ data: text, label: file.name })
      if (!current()) return
      const trajectory = await targetPlugin.builders.structure.parseTrajectory(data, format)
      if (!current()) return
      await targetPlugin.builders.structure.hierarchy.applyPreset(trajectory, 'default', {
        structure: { name: 'model', params: {} },
      })

      if (!current()) return
      if (loadTargetSlot === 'secondary') {
        setSecondaryFileName(artifact.file)
        updateWorkspace({ secondaryFile: artifact.file })
      } else {
        setMeta(structureMetaFromArtifact(artifact))
        setFileName(artifact.file)
        updateWorkspace({ primaryFile: artifact.file })
      }
    } catch (err: any) {
      setError(`Failed to load file: ${err.message}`)
    } finally {
      setLoading(false)
    }
  }, [activeWorkspace, clearSelection, loadTargetSlot, plugin, secondaryPlugin, setError, setFileName, setLoading, setMeta, setSecondaryFileName, updateWorkspace])

  const handleFileInput = useCallback((e: React.ChangeEvent<HTMLInputElement>) => {
    const files = Array.from(e.target.files || [])
    const file = files[0]
    if (!restricted && (files.length > 1 || (file && !/\.(pdb|cif|mmcif)$/i.test(file.name)))) {
      void useWorkspaceImportStore.getState().importFiles(files)
    } else if (file) void loadFile(file)
    if (inputRef.current) inputRef.current.value = ''
  }, [restricted, loadFile])

  return (
    <>
      <Button
        variant="outlined"
        disabled={importing || !activeWorkspace || activeWorkspace.effectiveRole === 'reader'}
        size="small"
        startIcon={<UploadFileIcon />}
        onClick={() => inputRef.current?.click()}
      >
        {restricted ? 'Import structure' : 'Import files'} {secondaryPlugin ? `→ ${loadTargetSlot === 'secondary' ? 'B' : 'A'}` : ''}
      </Button>
      <input
        ref={inputRef}
        type="file"
        multiple={!restricted}
        accept={restricted ? '.pdb' : undefined}
        onChange={handleFileInput}
        style={{ display: 'none' }}
      />
    </>
  )
}
