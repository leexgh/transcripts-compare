import React, { useMemo, useState } from 'react'
import { stripMark, type TranscriptRecord } from '../lib/visualizer'
import AlignmentView from './AlignmentView'

/**
 * Pairwise protein similarity for every transcript of a gene, plus an aligned view of the
 * selected pair.
 *
 * Identity is computed from a longest-common-subsequence alignment rather than position-by
 * -position, so an insertion near the N terminus does not make two otherwise identical
 * proteins look unrelated — which is exactly the case this tool exists to show (MYD88's
 * two transcripts differ by a 13-residue N-terminal block and are identical after it).
 */

interface Props {
  /** +1 when the page is counting the stop codon as a residue. */
  aaOffset?: number
  transcripts: TranscriptRecord[]
  initialA?:   string
  initialB?:   string
}

/** Matching blocks via a simple LCS over the two sequences, for the identity matrix. */
function matchingBlocks(a: string, b: string): [number, number, number][] {
  // Guard: full DP is O(n*m); these proteins run to ~5k residues, so cap and fall back.
  if (!a || !b) return []
  if (a === b) return [[0, 0, a.length]]
  const MAX = 4000
  if (a.length > MAX || b.length > MAX) {
    // Anchor on the common prefix and suffix, treat the middle as one divergent block.
    let p = 0
    while (p < a.length && p < b.length && a[p] === b[p]) p++
    let s = 0
    while (s < a.length - p && s < b.length - p
           && a[a.length - 1 - s] === b[b.length - 1 - s]) s++
    const out: [number, number, number][] = []
    if (p) out.push([0, 0, p])
    if (s) out.push([a.length - s, b.length - s, s])
    return out
  }
  const n = a.length, m = b.length
  const dp = new Uint16Array((n + 1) * (m + 1))
  for (let i = n - 1; i >= 0; i--) {
    for (let j = m - 1; j >= 0; j--) {
      dp[i * (m + 1) + j] = a[i] === b[j]
        ? dp[(i + 1) * (m + 1) + j + 1] + 1
        : Math.max(dp[(i + 1) * (m + 1) + j], dp[i * (m + 1) + j + 1])
    }
  }
  const blocks: [number, number, number][] = []
  let i = 0, j = 0, start: [number, number] | null = null
  while (i < n && j < m) {
    if (a[i] === b[j]) {
      if (!start) start = [i, j]
      i++; j++
    } else {
      if (start) { blocks.push([start[0], start[1], i - start[0]]); start = null }
      if (dp[(i + 1) * (m + 1) + j] >= dp[i * (m + 1) + j + 1]) i++
      else j++
    }
  }
  if (start) blocks.push([start[0], start[1], i - start[0]])
  return blocks
}

function identity(a: string, b: string): number | null {
  if (!a || !b) return null
  if (a === b) return 100
  const matched = matchingBlocks(a, b).reduce((n, blk) => n + blk[2], 0)
  return (matched / Math.max(a.length, b.length)) * 100
}

function cellColour(pct: number | null): string {
  if (pct === null) return 'bg-gray-100 text-gray-400'
  if (pct === 100) return 'bg-emerald-100 text-emerald-800'
  if (pct >= 99) return 'bg-lime-100 text-lime-900'
  if (pct >= 95) return 'bg-amber-100 text-amber-900'
  if (pct >= 80) return 'bg-orange-100 text-orange-900'
  return 'bg-red-100 text-red-900'
}

export default function SequenceCompare({ transcripts, initialA, initialB, aaOffset = 0 }: Props) {
  const withProtein = transcripts.filter(t => t.protein)
  const [pair, setPair] = useState<[string, string] | null>(() => {
    const a = withProtein.find(t => stripMark(t.id) === stripMark(initialA ?? ''))
    const b = withProtein.find(t => stripMark(t.id) === stripMark(initialB ?? ''))
    return a && b && a !== b ? [a.id, b.id] : null
  })
  const [open, setOpen] = useState(false)

  const matrix = useMemo(() => {
    const ids = withProtein.map(t => t.id)
    const out: Record<string, number | null> = {}
    for (let i = 0; i < ids.length; i++) {
      for (let j = i + 1; j < ids.length; j++) {
        out[`${ids[i]}|${ids[j]}`] =
          identity(withProtein[i].protein, withProtein[j].protein)
      }
    }
    return out
  }, [withProtein])

  const get = (x: string, y: string) =>
    x === y ? 100 : (matrix[`${x}|${y}`] ?? matrix[`${y}|${x}`] ?? null)

  const selected = pair
    ? [withProtein.find(t => t.id === pair[0]), withProtein.find(t => t.id === pair[1])]
    : [undefined, undefined]

  if (withProtein.length < 2) return null

  return (
    <section className="rounded border bg-white">
      <button onClick={() => setOpen(o => !o)}
              className="flex w-full items-center gap-2 px-3 py-2 text-left hover:bg-gray-50">
        <span className={`text-gray-400 transition-transform ${open ? 'rotate-90' : ''}`}>▶</span>
        <h2 className="text-sm font-semibold text-gray-800">Protein sequence comparison</h2>
        <span className="text-xs text-gray-500">
          {withProtein.length} transcripts · pairwise identity and alignment
        </span>
      </button>

      {open && (
        <div className="space-y-3 p-3 pt-0">
          <div className="overflow-x-auto">
            <table className="text-[11px]">
              <thead>
                <tr>
                  <th className="sticky left-0 bg-white px-2 py-1 text-left font-medium text-gray-600">
                    % identity
                  </th>
                  {withProtein.map(t => (
                    <th key={t.id} className="px-1 py-1 text-center font-mono font-normal text-gray-600">
                      <div className="max-w-[90px] truncate" title={stripMark(t.id)}>
                        {stripMark(t.id)}
                      </div>
                      <div className="text-[9px] text-gray-400">{t.protein.length + aaOffset} aa</div>
                    </th>
                  ))}
                </tr>
              </thead>
              <tbody>
                {withProtein.map(row => (
                  <tr key={row.id}>
                    <th className="sticky left-0 bg-white px-2 py-1 text-left font-mono font-normal text-gray-700">
                      <div className="max-w-[160px] truncate" title={stripMark(row.id)}>
                        {stripMark(row.id)}
                      </div>
                    </th>
                    {withProtein.map(col => {
                      const pct = get(row.id, col.id)
                      const self = row.id === col.id
                      return (
                        <td key={col.id} className="p-0.5">
                          <button
                            disabled={self}
                            onClick={() => setPair([row.id, col.id])}
                            title={self ? '' : `Align ${stripMark(row.id)} vs ${stripMark(col.id)}`}
                            className={`w-full rounded px-1 py-1 tabular-nums ${cellColour(pct)} ${
                              self ? 'opacity-40' : 'hover:ring-2 hover:ring-blue-400'} ${
                              pair && !self
                                && ((pair[0] === row.id && pair[1] === col.id)
                                 || (pair[1] === row.id && pair[0] === col.id))
                                ? 'ring-2 ring-blue-600' : ''}`}
                          >
                            {pct === null ? '—' : pct === 100 ? '100' : pct.toFixed(1)}
                          </button>
                        </td>
                      )
                    })}
                  </tr>
                ))}
              </tbody>
            </table>
          </div>

          {selected[0] && selected[1] && (
            <div>
              <div className="mb-2 flex flex-wrap items-baseline gap-2 text-xs">
                <span className="font-medium text-gray-800">Alignment</span>
                <span className="font-mono text-blue-700">{stripMark(selected[0].id)}</span>
                <span className="text-gray-400">vs</span>
                <span className="font-mono text-purple-700">{stripMark(selected[1].id)}</span>
              </div>
              <AlignmentView
                seq1={selected[0].protein}
                seq2={selected[1].protein}
                label1={stripMark(selected[0].id)}
                label2={stripMark(selected[1].id)}
                forceRun
              />
            </div>
          )}
        </div>
      )}
    </section>
  )
}
