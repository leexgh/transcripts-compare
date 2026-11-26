import React, { useMemo, useState } from 'react'
import { useNavigate, useSearchParams } from 'react-router-dom'
import { useVisualizerIndex } from '../hooks/useVisualizer'
import CanonicalPickFlow from './CanonicalPickFlow'
import {
  pickFor, pairDiff, stripMark, versionMark, baseId, markTooltip,
  type IndexGene, type VisualizerIndex,
} from '../lib/visualizer'

const DEFAULT_A = 'mskcc_isoform_grch38'
const DEFAULT_B = 'lv7_dmp_isoform'

type ColumnKey =
  | 'hgnc_id' | 'txA' | 'txB' | 'diff'
  | 'oncokb' | 'hotspots' | 'clinvar' | 'germline'

interface ColumnDef {
  key:     ColumnKey
  label:   string
  tooltip: string
  numeric: boolean
}

// Only the gene, role and note columns are shown unconditionally; everything else is
// opt-in through the Columns control, as agreed.
const OPTIONAL_COLUMNS: ColumnDef[] = [
  { key: 'txA',      label: 'Transcript A',   tooltip: 'Transcript chosen by list A', numeric: false },
  { key: 'txB',      label: 'Transcript B',   tooltip: 'Transcript chosen by list B', numeric: false },
  { key: 'diff',     label: 'Protein diff',   tooltip: 'Residues differing between the two transcripts', numeric: true },
  { key: 'hgnc_id',  label: 'HGNC ID',        tooltip: 'HGNC identifier', numeric: false },
  { key: 'oncokb',   label: 'OncoKB',         tooltip: 'OncoKB variants curated on this gene', numeric: true },
  { key: 'hotspots', label: 'Hotspots',       tooltip: 'Cancer hotspot variants', numeric: true },
  { key: 'clinvar',  label: 'ClinVar P/LP',   tooltip: 'Pathogenic + likely pathogenic ClinVar variants', numeric: true },
  { key: 'germline', label: 'Germline intronic', tooltip: 'Germline intronic variants (GRCh37)', numeric: true },
]
const DEFAULT_VISIBLE: ColumnKey[] = ['diff']

interface Row {
  gene:     IndexGene
  idA:      string
  idB:      string
  diff:     number | null
  status:   'same' | 'different' | 'only-a' | 'only-b' | 'neither'
}

function statusOf(idA: string, idB: string, diff: number | null): Row['status'] {
  if (!idA && !idB) return 'neither'
  if (idA && !idB) return 'only-a'
  if (!idA && idB) return 'only-b'
  if (baseId(idA) === baseId(idB)) return 'same'
  return diff === 0 ? 'same' : 'different'
}

const STATUS_STYLE: Record<Row['status'], string> = {
  same:      'bg-green-100 text-green-700',
  different: 'bg-amber-100 text-amber-800',
  'only-a':  'bg-blue-100 text-blue-700',
  'only-b':  'bg-purple-100 text-purple-700',
  neither:   'bg-gray-100 text-gray-500',
}
const STATUS_LABEL: Record<Row['status'], string> = {
  same: 'Same protein', different: 'Different', 'only-a': 'Only in A',
  'only-b': 'Only in B', neither: 'In neither',
}

function TranscriptCell({ id }: { id: string }) {
  if (!id) return <span className="text-gray-400">—</span>
  const mark = versionMark(id)
  return (
    <span className="font-mono text-xs">
      {stripMark(id)}
      {mark && (
        <span
          className={mark === '!' ? 'text-red-500' : 'text-amber-500'}
          title={markTooltip(mark)}
        >{mark}</span>
      )}
    </span>
  )
}

/** Short, derived summary of what to look at when the note column has nothing curated. */
function derivedNote(row: Row, index: VisualizerIndex): string {
  const { gene, idA, idB, diff, status } = row
  if (status === 'only-a') return 'Present only in list A — the other list has no transcript for this gene.'
  if (status === 'only-b') return 'Present only in list B — the other list has no transcript for this gene.'
  if (status === 'neither') return 'Neither list carries a transcript for this gene.'
  if (baseId(idA) === baseId(idB)) return 'Both lists choose the same transcript.'
  if (diff === 0) return 'Different transcript ids but an identical protein — nothing shifts.'

  const bits: string[] = []
  if (diff !== null) bits.push(`${diff} residue${diff === 1 ? '' : 's'} differ`)
  else bits.push('protein sequences could not be compared')
  if (gene.counts.oncokb) bits.push(`${gene.counts.oncokb} OncoKB variant${gene.counts.oncokb === 1 ? '' : 's'} to re-check`)
  if (gene.counts.hotspots) bits.push(`${gene.counts.hotspots} hotspot${gene.counts.hotspots === 1 ? '' : 's'}`)
  if (gene.counts.clinvar_path_lp) bits.push(`${gene.counts.clinvar_path_lp} pathogenic ClinVar`)
  if (gene.counts.germline_intronic) bits.push(`${gene.counts.germline_intronic} germline intronic`)
  return bits.join(' · ')
}

export default function TranscriptVisualizerTab() {
  const { data, loading, error } = useVisualizerIndex()
  const [params, setParams] = useSearchParams()
  const navigate = useNavigate()
  const [showColumns, setShowColumns] = useState(false)

  const listA = params.get('a') ?? DEFAULT_A
  const listB = params.get('b') ?? DEFAULT_B
  const search = params.get('q') ?? ''
  const sortKey = params.get('sort') ?? 'diff'
  const sortDesc = params.get('dir') !== 'asc'
  const visible = new Set<ColumnKey>(
    params.has('cols')
      ? (params.get('cols')!.split(',').filter(Boolean) as ColumnKey[])
      : DEFAULT_VISIBLE,
  )

  const update = (changes: Record<string, string | null>) => {
    setParams(prev => {
      const next = new URLSearchParams(prev)
      for (const [k, v] of Object.entries(changes)) {
        if (v === null || v === '') next.delete(k)
        else next.set(k, v)
      }
      return next
    }, { replace: true })
  }

  const rows = useMemo<Row[]>(() => {
    if (!data) return []
    const out: Row[] = []
    for (const gene of data.genes) {
      const idA = pickFor(gene, listA)
      const idB = pickFor(gene, listB)
      if (!idA && !idB) continue       // union of the two lists only
      const diff = pairDiff(gene, idA, idB)
      out.push({ gene, idA, idB, diff, status: statusOf(idA, idB, diff) })
    }
    return out
  }, [data, listA, listB])

  const filtered = useMemo(() => {
    const q = search.trim().toLowerCase()
    if (!q) return rows
    return rows.filter(r =>
      r.gene.gene.toLowerCase().includes(q)
      || r.gene.hgnc_id.toLowerCase().includes(q)
      || r.idA.toLowerCase().includes(q)
      || r.idB.toLowerCase().includes(q))
  }, [rows, search])

  const sorted = useMemo(() => {
    const value = (r: Row): number | string => {
      switch (sortKey) {
        case 'gene':     return r.gene.gene
        case 'role':     return r.gene.role || 'zzz'
        case 'hgnc_id':  return r.gene.hgnc_id
        case 'txA':      return r.idA
        case 'txB':      return r.idB
        case 'oncokb':   return r.gene.counts.oncokb
        case 'hotspots': return r.gene.counts.hotspots
        case 'clinvar':  return r.gene.counts.clinvar_path_lp
        case 'germline': return r.gene.counts.germline_intronic
        default:         return r.diff === null ? -1 : r.diff
      }
    }
    const copy = [...filtered]
    copy.sort((a, b) => {
      const va = value(a), vb = value(b)
      const cmp = typeof va === 'number' && typeof vb === 'number'
        ? va - vb
        : String(va).localeCompare(String(vb))
      return sortDesc ? -cmp : cmp
    })
    return copy
  }, [filtered, sortKey, sortDesc])

  if (loading) return <div className="flex-1 flex items-center justify-center text-gray-500">Loading transcript data…</div>
  if (error)   return <div className="flex-1 flex items-center justify-center text-red-600">Error: {error}</div>
  if (!data)   return null

  const lists = data.meta.lists
  const labelOf = (key: string) => lists.find(l => l.key === key)?.label ?? key
  const sortBy = (key: string) =>
    update({ sort: key, dir: sortKey === key && sortDesc ? 'asc' : 'desc' })

  const header = (key: string, label: string, title?: string) => (
    <th
      key={key}
      title={title}
      onClick={() => sortBy(key)}
      className="px-3 py-2 text-left font-semibold text-gray-700 cursor-pointer select-none hover:bg-gray-100 whitespace-nowrap"
    >
      {label}
      {sortKey === key && <span className="ml-1 text-gray-400">{sortDesc ? '▼' : '▲'}</span>}
    </th>
  )

  const summary = sorted.reduce((acc, r) => { acc[r.status]++; return acc },
    { same: 0, different: 0, 'only-a': 0, 'only-b': 0, neither: 0 } as Record<Row['status'], number>)

  return (
    <div className="flex flex-col flex-1 overflow-hidden">
      <CanonicalPickFlow />

      <div className="flex flex-wrap items-end gap-3 px-4 py-3 border-b bg-white">
        <label className="flex flex-col gap-1">
          <span className="text-xs font-medium text-gray-600">Isoform list A</span>
          <select
            value={listA}
            onChange={e => update({ a: e.target.value })}
            className="border rounded px-2 py-1 text-sm min-w-[240px]"
          >
            {lists.map(l => (
              <option key={l.key} value={l.key}>{l.label} · {l.assembly}</option>
            ))}
          </select>
        </label>

        <label className="flex flex-col gap-1">
          <span className="text-xs font-medium text-gray-600">Isoform list B</span>
          <select
            value={listB}
            onChange={e => update({ b: e.target.value })}
            className="border rounded px-2 py-1 text-sm min-w-[240px]"
          >
            {lists.map(l => (
              <option key={l.key} value={l.key}>{l.label} · {l.assembly}</option>
            ))}
          </select>
        </label>

        <label className="flex flex-col gap-1">
          <span className="text-xs font-medium text-gray-600">Search</span>
          <input
            value={search}
            onChange={e => update({ q: e.target.value })}
            placeholder="gene, HGNC id or transcript"
            className="border rounded px-2 py-1 text-sm w-56"
          />
        </label>

        <div className="relative">
          <button
            onClick={() => setShowColumns(s => !s)}
            className="border rounded px-3 py-1 text-sm hover:bg-gray-50"
          >
            Columns ▾
          </button>
          {showColumns && (
            <div className="absolute z-20 mt-1 w-64 rounded border bg-white shadow-lg p-2">
              <p className="px-1 pb-1 text-xs text-gray-500">
                Gene, role and note are always shown.
              </p>
              {OPTIONAL_COLUMNS.map(col => (
                <label key={col.key} className="flex items-center gap-2 px-1 py-1 text-sm hover:bg-gray-50 rounded cursor-pointer">
                  <input
                    type="checkbox"
                    checked={visible.has(col.key)}
                    onChange={() => {
                      const next = new Set(visible)
                      next.has(col.key) ? next.delete(col.key) : next.add(col.key)
                      update({ cols: [...next].join(',') || 'none' })
                    }}
                  />
                  <span className="flex-1">{col.label}</span>
                </label>
              ))}
            </div>
          )}
        </div>

        <div className="ml-auto text-xs text-gray-600">
          <div className="font-medium">{sorted.length} genes in the union</div>
          <div className="flex gap-2 mt-0.5">
            {(['same', 'different', 'only-a', 'only-b'] as const).map(s =>
              summary[s] ? (
                <span key={s} className={`px-1.5 py-0.5 rounded ${STATUS_STYLE[s]}`}>
                  {STATUS_LABEL[s]}: {summary[s]}
                </span>
              ) : null)}
          </div>
        </div>
      </div>

      <div className="flex-1 overflow-auto">
        <table className="min-w-full text-sm border-collapse">
          <thead className="sticky top-0 bg-gray-50 border-b z-10">
            <tr>
              {header('gene', 'Gene')}
              {header('role', 'OncoKB role', 'Oncogene / tumour suppressor classification')}
              {OPTIONAL_COLUMNS.filter(c => visible.has(c.key)).map(c =>
                header(c.key, c.key === 'txA' ? `A: ${labelOf(listA)}`
                  : c.key === 'txB' ? `B: ${labelOf(listB)}` : c.label, c.tooltip))}
              <th className="px-3 py-2 text-left font-semibold text-gray-700">Status</th>
              <th className="px-3 py-2 text-left font-semibold text-gray-700">What to look at</th>
            </tr>
          </thead>
          <tbody>
            {sorted.map(row => {
              const g = row.gene
              return (
                <tr key={g.gene} className="border-b hover:bg-blue-50/40">
                  <td className="px-3 py-1.5">
                    <button
                      onClick={() => navigate(`/gene/${encodeURIComponent(g.gene)}?a=${listA}&b=${listB}`)}
                      className="font-medium text-blue-700 hover:underline"
                    >
                      {g.gene}
                    </button>
                  </td>
                  <td className="px-3 py-1.5 text-xs text-gray-700">{g.role || '—'}</td>
                  {visible.has('txA') && <td className="px-3 py-1.5"><TranscriptCell id={row.idA} /></td>}
                  {visible.has('txB') && <td className="px-3 py-1.5"><TranscriptCell id={row.idB} /></td>}
                  {visible.has('diff') && (
                    <td className="px-3 py-1.5 text-right tabular-nums">
                      {row.diff === null ? <span className="text-gray-400">n/a</span>
                        : row.diff === 0 ? <span className="text-green-700">0</span>
                        : <span className="font-medium text-amber-800">{row.diff}</span>}
                    </td>
                  )}
                  {visible.has('hgnc_id') && <td className="px-3 py-1.5 text-xs text-gray-600">{g.hgnc_id}</td>}
                  {visible.has('oncokb') && <td className="px-3 py-1.5 text-right tabular-nums">{g.counts.oncokb || '—'}</td>}
                  {visible.has('hotspots') && <td className="px-3 py-1.5 text-right tabular-nums">{g.counts.hotspots || '—'}</td>}
                  {visible.has('clinvar') && <td className="px-3 py-1.5 text-right tabular-nums">{g.counts.clinvar_path_lp || '—'}</td>}
                  {visible.has('germline') && <td className="px-3 py-1.5 text-right tabular-nums">{g.counts.germline_intronic || '—'}</td>}
                  <td className="px-3 py-1.5">
                    <span className={`px-1.5 py-0.5 rounded text-xs ${STATUS_STYLE[row.status]}`}>
                      {STATUS_LABEL[row.status]}
                    </span>
                  </td>
                  <td className="px-3 py-1.5 text-xs text-gray-700 max-w-xl">
                    {g.warnings?.length > 0 && (
                      <div className="mb-1 flex flex-wrap gap-1">
                        {g.warnings.map((w, i) => (
                          <span
                            key={i}
                            title={w.text}
                            className={`rounded px-1.5 py-0.5 text-[10px] font-medium ${
                              w.level === 'high' ? 'bg-red-100 text-red-800'
                                : w.level === 'medium' ? 'bg-amber-100 text-amber-800'
                                : 'bg-gray-100 text-gray-600'}`}
                          >
                            {w.code === 'oncokb_renumbering' ? 'OncoKB renumbered'
                              : w.code === 'retired_transcript' ? 'Retired transcript'
                              : w.code === 'lift_failed' ? 'No GRCh38 lift'
                              : w.code === 'guessed_version' ? 'Guessed version'
                              : 'Baitset gap'}
                          </span>
                        ))}
                      </div>
                    )}
                    {listA === 'mskcc_isoform_grch38' || listB === 'mskcc_isoform_grch38'
                      ? (g.note || derivedNote(row, data))
                      : derivedNote(row, data)}
                  </td>
                </tr>
              )
            })}
          </tbody>
        </table>
        {!sorted.length && (
          <div className="p-8 text-center text-gray-500">No genes match.</div>
        )}
      </div>
    </div>
  )
}
