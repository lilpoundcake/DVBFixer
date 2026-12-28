import { lazy, Suspense } from 'react'

const App = lazy(() => import('./App'))

export function LazyApp() {
  return (
    <Suspense fallback={<div role="status" style={{ padding: 32 }}>Loading workspace…</div>}>
      <App />
    </Suspense>
  )
}
