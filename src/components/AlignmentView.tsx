import React, { useMemo, useEffect } from 'react'
import { buildDiffBlocks } from '../lib/alignment'
import { useAlignWorker } from '../hooks/useAlignWorker'
import { computeSimilarity } from '../lib/similarity'

const ROW_WIDTH = 60

/**
 * Row-wrapped pairwise protein alignment.
 *
 * Extracted from ProteinComparePage so the gene page shows the same view rather than a
 * second, different one. Long sequences are aligned in a Web Worker, which is why the
 * component owns its own running / error states.
 */
export default function AlignmentView({ seq1, seq2, label1, label2, forceRun }: {
  seq1: string; seq2: string; label1: string; label2: string; forceRun: boolean
}) {
  // Hooks must be called unconditionally — check for missing seqs after.
  const { result, status, isLong, run } = useAlignWorker(seq1, seq2)
  const sim = useMemo(() => computeSimilarity(seq1, seq2), [seq1, seq2])

  // When "Compute All Pairwise" is clicked (forceRun=true), auto-trigger this
  // pair's alignment too. Also re-fires if the selected pair changes while
  // forceRun is already set.
  useEffect(() => {
    if (forceRun && isLong && seq1 && seq2) run()
  }, [forceRun, seq1, seq2, isLong, run])

  if (!seq1 || !seq2) {
    return <p className="text-gray-400 text-sm">Sequence not available for one or both transcripts.</p>
  }

  const blocks = result ? buildDiffBlocks(result.seq1Aligned, result.seq2Aligned) : []

  const subs = blocks.filter(b => b.type === 'sub').length
  const ins  = blocks.filter(b => b.type === 'ins').length
  const dels = blocks.filter(b => b.type === 'del').length

  // Build rows of ROW_WIDTH aligned columns
  const rows: Array<{ a1: string[]; a2: string[]; startPos1: number; startPos2: number }> = []
  if (result) {
    const n = result.seq1Aligned.length
    let pos1 = 0, pos2 = 0
    for (let start = 0; start < n; start += ROW_WIDTH) {
      const chunk1 = result.seq1Aligned.slice(start, start + ROW_WIDTH).split('')
      const chunk2 = result.seq2Aligned.slice(start, start + ROW_WIDTH).split('')
      rows.push({ a1: chunk1, a2: chunk2, startPos1: pos1 + 1, startPos2: pos2 + 1 })
      for (let i = start; i < Math.min(start + ROW_WIDTH, n); i++) {
        if (result.seq1Aligned[i] !== '-') pos1++
        if (result.seq2Aligned[i] !== '-') pos2++
      }
    }
  }

  function charColor(c1: string, c2: string, which: 1 | 2): string {
    const c = which === 1 ? c1 : c2
    if (c === '-') return 'text-red-500 bg-red-50'
    if (c1 === c2) return 'text-gray-700'
    return 'text-amber-700 bg-amber-50 font-bold'
  }

  return (
    <div>
      {status === 'running' && (
        <div className="mb-4 flex items-center gap-2 text-sm text-gray-500">
          <svg className="h-4 w-4 animate-spin text-blue-500" viewBox="0 0 24 24" fill="none">
            <circle className="opacity-25" cx="12" cy="12" r="10" stroke="currentColor" strokeWidth="4" />
            <path className="opacity-75" fill="currentColor" d="M4 12a8 8 0 018-8v8H4z" />
          </svg>
          Computing alignment…
        </div>
      )}

      {status === 'error' && (
        <div className="mb-4 rounded border border-red-200 bg-red-50 px-4 py-3 text-sm text-red-700">
          Alignment failed. The sequences may be too large for available memory.
          <button onClick={run} className="ml-3 underline hover:no-underline">Retry</button>
        </div>
      )}

      {result && (
        <>
          {/* Summary */}
          <div className="flex gap-4 mb-3 text-xs text-gray-600">
            <span className="font-medium">{sim.pct !== null ? sim.pct.toFixed(2) : result.pct.toFixed(2)}% similarity</span>
            <span>{sim.pct !== null ? sim.diff_count : result.diffCount} differences</span>
            {subs > 0 && <span className="text-amber-600">{subs} substitution{subs !== 1 ? 's' : ''}</span>}
            {ins  > 0 && <span className="text-green-600">{ins} insertion{ins !== 1 ? 's' : ''}</span>}
            {dels > 0 && <span className="text-red-600">{dels} deletion{dels !== 1 ? 's' : ''}</span>}
          </div>

          {/* Alignment rows */}
          <div className="font-mono text-xs overflow-x-auto">
            {rows.map((row, ri) => (
              <div key={ri} className="mb-3">
                <div className="flex items-baseline gap-2">
                  <span className="text-gray-400 w-32 shrink-0 truncate">{label1}</span>
                  <span className="text-gray-400 w-8 text-right">{row.startPos1}</span>
                  <span>
                    {row.a1.map((c, i) => (
                      <span key={i} className={charColor(c, row.a2[i], 1)}>{c}</span>
                    ))}
                  </span>
                </div>
                <div className="flex items-baseline gap-2">
                  <span className="text-gray-400 w-32 shrink-0 truncate">{label2}</span>
                  <span className="text-gray-400 w-8 text-right">{row.startPos2}</span>
                  <span>
                    {row.a2.map((c, i) => (
                      <span key={i} className={charColor(row.a1[i], c, 2)}>{c}</span>
                    ))}
                  </span>
                </div>
              </div>
            ))}
          </div>

          {/* Diff table */}
          {blocks.length > 0 && (
            <details className="mt-4">
              <summary className="text-xs text-blue-600 cursor-pointer hover:underline">
                Show diff table ({blocks.length} events)
              </summary>
              <table className="mt-2 text-xs border-collapse w-full max-w-lg">
                <thead>
                  <tr className="bg-gray-50">
                    <th className="text-left px-2 py-1 border text-gray-600">Pos ({label1})</th>
                    <th className="text-left px-2 py-1 border text-gray-600">Pos ({label2})</th>
                    <th className="text-left px-2 py-1 border text-gray-600">{label1}</th>
                    <th className="text-left px-2 py-1 border text-gray-600">{label2}</th>
                    <th className="text-left px-2 py-1 border text-gray-600">Type</th>
                  </tr>
                </thead>
                <tbody>
                  {blocks.map((b, i) => (
                    <tr key={i} className="border-b">
                      <td className="px-2 py-1 border">{b.pos1 + 1}</td>
                      <td className="px-2 py-1 border">{b.pos2 + 1}</td>
                      <td className="px-2 py-1 border font-mono">{b.seq1chars || '—'}</td>
                      <td className="px-2 py-1 border font-mono">{b.seq2chars || '—'}</td>
                      <td className="px-2 py-1 border capitalize">{b.type}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </details>
          )}
        </>
      )}
    </div>
  )
}
