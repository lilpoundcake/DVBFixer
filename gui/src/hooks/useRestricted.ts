import { createContext, useContext } from 'react'

export const RestrictedContext = createContext(false)
export const useRestricted = () => useContext(RestrictedContext)
export const CpuContext = createContext<{ modeller: boolean } | undefined>(undefined)
export const useCpu = () => useContext(CpuContext)
export const TemporaryStorageContext = createContext(false)
export const useTemporaryStorage = () => useContext(TemporaryStorageContext)
export const LogoutContext = createContext<(() => void) | null>(null)
export const useLogout = () => useContext(LogoutContext)
export const AccountContext = createContext<{ id: string; name: string; admin: boolean } | null>(null)
export const useAccount = () => useContext(AccountContext)
