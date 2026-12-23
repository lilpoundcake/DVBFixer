import { createContext, useContext } from 'react'

export const RestrictedContext = createContext(false)
export const useRestricted = () => useContext(RestrictedContext)
export const TemporaryStorageContext = createContext(false)
export const useTemporaryStorage = () => useContext(TemporaryStorageContext)
