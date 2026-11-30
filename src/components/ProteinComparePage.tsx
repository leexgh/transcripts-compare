import React, { useMemo, useState, useEffect, useRef } from 'react'
import { useGeneData } from '../hooks/useGeneData'
import { buildDiffBlocks, LONG_SEQ_THRESHOLD } from '../lib/alignment'
import type { AlignmentResult } from '../lib/alignment'
import { useAlignWorker } from '../hooks/useAlignWorker'
import { computeSimilarity } from '../lib/similarity'
import AlignmentView from './AlignmentView'

// ---------------------------------------------------------------------------
// URL params: ?gene=PIK3CA&txs=ENST1,NM1&labels=MSKCC37,ClinRef
// ---------------------------------------------------------------------------
function parseParams() {
  const hash = window.location.hash  // e.g. "#/compare-protein?gene=...&txs=..."
  const qmark = hash.indexOf('?')
  if (qmark === -1) return { gene: '', txs: [], labels: [] }
  const raw = hash.slice(qmark + 1)
  const p = new URLSearchParams(raw)
  const txs = (p.get('txs') ?? '').split(',').map(s => s.trim()).filter(Boolean)
  const labelsRaw = (p.get('labels') ?? '').split(',').map(s => s.trim())
  const labels = txs.map((_, i) => labelsRaw[i] ?? txs[i])
  return { gene: p.get('gene') ?? '', txs, labels }
}

// ---------------------------------------------------------------------------
// Pct color helper
// ---------------------------------------------------------------------------
function pctBg(pct: number | null): string {
  if (pct === null) return 'bg-gray-100 text-gray-400'
  if (pct === 100)  return 'bg-green-100 text-green-800'
  if (pct >= 99)    return 'bg-yellow-50 text-yellow-800'
  if (pct >= 95)    return 'bg-orange-50 text-orange-700'
  return 'bg-red-50 text-red-700'
}

// ---------------------------------------------------------------------------
// Alignment viewer
// ---------------------------------------------------------------------------
const ROW_WIDTH = 60

// ---------------------------------------------------------------------------
// Heatmap
// ---------------------------------------------------------------------------
type MatrixCell = number | null | 'long'

function buildInitialMatrix(
  n: number,
  txIds: string[],
  seqIndex: Map<string, string>,
): MatrixCell[][] {
  const m: MatrixCell[][] = []
  for (let i = 0; i < n; i++) {
    m.push([])
    for (let j = 0; j < n; j++) {
      if (i === j) { m[i].push(100); continue }
      const s1 = seqIndex.get(txIds[i]) ?? ''
      const s2 = seqIndex.get(txIds[j]) ?? ''
      if (!s1 || !s2) { m[i].push(null); continue }
      if (s1.length > LONG_SEQ_THRESHOLD || s2.length > LONG_SEQ_THRESHOLD) {
        m[i].push('long'); continue
      }
      m[i].push(computeSimilarity(s1, s2).pct)
    }
  }
  return m
}

function Heatmap({ txIds, labels, seqIndex, onSelect, onRunAll }: {
  txIds: string[]
  labels: string[]
  seqIndex: Map<string, string>
  onSelect: (i: number, j: number) => void
  onRunAll: () => void
}) {
  const n = txIds.length

  const [matrix, setMatrix] = useState<MatrixCell[][]>(() =>
    buildInitialMatrix(n, txIds, seqIndex)
  )
  const [done, setDone]   = useState(0)
  const [total, setTotal] = useState(0)
  const workersRef = useRef<Worker[]>([])

  // Terminate all workers on unmount
  useEffect(() => () => { workersRef.current.forEach(w => w.terminate()) }, [])

  const hasLong   = matrix.some(row => row.includes('long'))
  const isRunning = total > 0 && done < total

  const runAll = () => {
    // Collect unique pairs from upper triangle only; mirror result to lower
    const longPairs: [number, number][] = []
    for (let i = 0; i < n; i++)
      for (let j = i + 1; j < n; j++)
        if (matrix[i][j] === 'long') longPairs.push([i, j])

    if (longPairs.length === 0) return

    onRunAll()
    setTotal(longPairs.length)
    setDone(0)
    workersRef.current.forEach(w => w.terminate())
    workersRef.current = []

    for (const [i, j] of longPairs) {
      const s1 = seqIndex.get(txIds[i]) ?? ''
      const s2 = seqIndex.get(txIds[j]) ?? ''
      const worker = new Worker(
        new URL('../workers/alignWorker.ts', import.meta.url),
        { type: 'module' },
      )
      workersRef.current.push(worker)
      worker.postMessage({ seq1: s1, seq2: s2 })
      worker.onmessage = (e: MessageEvent<AlignmentResult>) => {
        const pct = e.data.pct
        setMatrix(prev => {
          const next = prev.map(row => [...row])
          next[i][j] = pct
          next[j][i] = pct
          return next
        })
        setDone(d => d + 1)
        worker.terminate()
      }
      worker.onerror = () => {
        setDone(d => d + 1)
        worker.terminate()
      }
    }
  }

  return (
    <div>
      {hasLong && !isRunning && (
        <div className="mb-3 flex items-center gap-3 rounded border border-amber-200 bg-amber-50 px-3 py-2 text-sm text-amber-800">
          <span>⚠ Some pairs have sequences &gt;{LONG_SEQ_THRESHOLD} AA — similarity not yet computed.</span>
          <button
            onClick={runAll}
            className="shrink-0 rounded bg-amber-700 px-3 py-1 text-xs font-medium text-white hover:bg-amber-800"
          >
            Compute All Pairwise
          </button>
        </div>
      )}
      {isRunning && (
        <div className="mb-3 flex items-center gap-2 text-sm text-gray-500">
          <svg className="h-4 w-4 animate-spin text-blue-500" viewBox="0 0 24 24" fill="none">
            <circle className="opacity-25" cx="12" cy="12" r="10" stroke="currentColor" strokeWidth="4" />
            <path className="opacity-75" fill="currentColor" d="M4 12a8 8 0 018-8v8H4z" />
          </svg>
          Computing… {done} / {total} pairs done
        </div>
      )}
      <table className="border-collapse text-xs">
        <thead>
          <tr>
            <th />
            {labels.map((l, j) => (
              <th key={j} className="px-2 py-1 text-gray-600 font-medium max-w-24 truncate">{l}</th>
            ))}
          </tr>
        </thead>
        <tbody>
          {matrix.map((row, i) => (
            <tr key={i}>
              <td className="px-2 py-1 text-gray-600 font-medium text-right">{labels[i]}</td>
              {row.map((cell, j) => {
                const isLongCell = cell === 'long'
                const pct = (cell === 'long' || cell === null) ? null : cell
                return (
                  <td
                    key={j}
                    className={`px-3 py-2 text-center cursor-pointer border ${isLongCell ? 'bg-amber-50 text-amber-600' : pctBg(pct)} ${i === j ? 'opacity-50' : 'hover:ring-2 hover:ring-blue-300'}`}
                    onClick={() => i !== j && onSelect(i, j)}
                    title={
                      i === j ? labels[i] :
                      isLongCell ? `${labels[i]} vs ${labels[j]}: sequences >${LONG_SEQ_THRESHOLD} AA — click "Compute All Pairwise" above` :
                      `${labels[i]} vs ${labels[j]}: ${pct !== null ? pct.toFixed(2) + '%' : 'N/A'}`
                    }
                  >
                    {i === j
                      ? '100%'
                      : isLongCell
                        ? '—'
                        : pct !== null ? (pct === 100 ? '100%' : `${pct.toFixed(2)}%`) : 'N/A'}
                  </td>
                )
              })}
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  )
}

// ---------------------------------------------------------------------------
// Main page
// ---------------------------------------------------------------------------
export default function ProteinComparePage() {
  const { gene, txs, labels } = useMemo(parseParams, [])
  const { data, loading, error } = useGeneData()
  const [selected, setSelected] = useState<[number, number]>([0, Math.min(1, txs.length - 1)])
  const [forceRun, setForceRun] = useState(false)

  const seqIndex = useMemo(() => {
    const m = new Map<string, string>()
    if (!data) return m
    for (const g of data.genes)
      for (const tx of g.transcripts)
        if (tx.sequence) m.set(tx.id, tx.sequence)
    return m
  }, [data])

  if (!txs.length) return (
    <div className="p-8 text-gray-500">No transcripts specified in URL.</div>
  )

  if (loading) return (
    <div className="p-8 text-gray-500">Loading sequence data…</div>
  )
  if (error) return (
    <div className="p-8 text-red-500">Error: {error}</div>
  )

  const [i, j] = selected
  const seq1 = seqIndex.get(txs[i]) ?? ''
  const seq2 = seqIndex.get(txs[j]) ?? ''

  return (
    <div className="p-6 max-w-5xl mx-auto">
      <h1 className="text-xl font-bold text-gray-800 mb-1">
        Protein Compare — {gene}
      </h1>
      <p className="text-xs text-gray-400 mb-6 font-mono break-all">
        {window.location.href}
      </p>

      {/* Transcript list */}
      <div className="mb-6">
        <h2 className="text-sm font-semibold text-gray-600 mb-2">Transcripts</h2>
        <div className="flex flex-wrap gap-2">
          {txs.map((tx, idx) => {
            const seq = seqIndex.get(tx)
            const isLong = seq && seq.length > LONG_SEQ_THRESHOLD
            return (
              <span key={idx} className="inline-flex flex-col text-xs border rounded px-2 py-1 bg-white">
                <span className="font-medium text-blue-700">{labels[idx]}</span>
                <span className="font-mono text-gray-500">{tx}</span>
                <span className={isLong ? 'text-amber-600 font-medium' : 'text-gray-400'}>
                  {seq ? `${seq.length.toLocaleString()} AA${isLong ? ' ⚠' : ''}` : 'no sequence'}
                </span>
              </span>
            )
          })}
        </div>
      </div>

      {/* Heatmap */}
      <div className="mb-6">
        <h2 className="text-sm font-semibold text-gray-600 mb-2">Pairwise Similarity</h2>
        <p className="text-xs text-gray-400 mb-2">Click a cell to view alignment below.</p>
        <Heatmap
          txIds={txs}
          labels={labels}
          seqIndex={seqIndex}
          onSelect={(a, b) => setSelected([a, b])}
          onRunAll={() => setForceRun(true)}
        />
      </div>

      {/* Alignment view */}
      <div>
        <h2 className="text-sm font-semibold text-gray-600 mb-2">
          Alignment: <span className="text-blue-600">{labels[i]}</span> vs <span className="text-blue-600">{labels[j]}</span>
        </h2>
        <div className="text-xs text-gray-400 mb-3 font-mono">
          <div>{txs[i]} ({seq1.length.toLocaleString()} AA)</div>
          <div>{txs[j]} ({seq2.length.toLocaleString()} AA)</div>
        </div>
        <AlignmentView
          seq1={seq1}
          seq2={seq2}
          label1={labels[i]}
          label2={labels[j]}
          forceRun={forceRun}
        />
      </div>
    </div>
  )
}
