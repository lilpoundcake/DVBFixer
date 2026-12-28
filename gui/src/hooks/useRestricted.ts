import { createContext, useContext } from 'react'

import { capabilities, type ServerProfile } from '../lib/profile'

export const ProfileContext = createContext<ServerProfile | undefined>(undefined)
export const useCapabilities = () => capabilities(useContext(ProfileContext))
export const CpuContext = createContext<{ modeller: boolean } | undefined>(undefined)
export const useCpu = () => useContext(CpuContext)
export const TemporaryStorageContext = createContext(false)
export const useTemporaryStorage = () => useContext(TemporaryStorageContext)
export const LogoutContext = createContext<(() => void) | null>(null)
export const useLogout = () => useContext(LogoutContext)
export const AccountContext = createContext<{ id: string; name: string; admin: boolean } | null>(null)
export const useAccount = () => useContext(AccountContext)
