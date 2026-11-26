import { useState, useEffect, useRef } from 'react'
import type { VisualizerIndex, GeneShard } from '../lib/visualizer'

/** The slim table payload. Loaded once and shared across the tab and gene pages. */
let indexPromise: Promise<VisualizerIndex> | null = null

export function useVisualizerIndex() {
  const [data, setData]       = useState<VisualizerIndex | null>(null)
  const [loading, setLoading] = useState(true)
  const [error, setError]     = useState<string | null>(null)

  useEffect(() => {
    if (!indexPromise) {
      indexPromise = fetch('./data/v2/index.json').then(r => {
        if (!r.ok) throw new Error(`index.json: HTTP ${r.status}`)
        return r.json()
      })
    }
    let alive = true
    indexPromise
      .then(d => { if (alive) { setData(d); setLoading(false) } })
      .catch(e => { if (alive) { setError(String(e.message ?? e)); setLoading(false) } })
    return () => { alive = false }
  }, [])

  return { data, loading, error }
}

/** One gene's annotations, fetched on demand so the table stays light. */
const shardCache = new Map<string, Promise<GeneShard>>()

export function useGeneShard(gene: string | undefined) {
  const [data, setData]       = useState<GeneShard | null>(null)
  const [loading, setLoading] = useState(!!gene)
  const [error, setError]     = useState<string | null>(null)
  const requested = useRef<string | undefined>()

  useEffect(() => {
    if (!gene) { setData(null); setLoading(false); return }
    requested.current = gene
    setLoading(true)
    setError(null)

    if (!shardCache.has(gene)) {
      shardCache.set(gene, fetch(`./data/v2/genes/${encodeURIComponent(gene)}.json`)
        .then(r => {
          if (!r.ok) throw new Error(`${gene}: HTTP ${r.status}`)
          return r.json()
        }))
    }
    let alive = true
    shardCache.get(gene)!
      .then(d => { if (alive && requested.current === gene) { setData(d); setLoading(false) } })
      .catch(e => {
        if (alive && requested.current === gene) {
          shardCache.delete(gene)
          setError(String(e.message ?? e))
          setLoading(false)
        }
      })
    return () => { alive = false }
  }, [gene])

  return { data, loading, error }
}
