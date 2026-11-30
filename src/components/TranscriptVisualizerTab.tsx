import React, { useMemo, useState } from 'react'
import { useSearchParams } from 'react-router-dom'
import { useVisualizerIndex } from '../hooks/useVisualizer'
import CanonicalPickFlow from './CanonicalPickFlow'
import {
  pickFor, pairDiff, stripMark, versionMark, sameTranscript, markTooltip, maneLabel,
  warningsFor, annotationChanges, comparePlacements,
  type IndexGene, type VisualizerIndex, type ManeStatus,
} from '../lib/visualizer'

const DEFAULT_A = 'lv7_dmp_isoform'
const DEFAULT_B = 'mskcc_isoform_grch38'

type Scope = 'union' | 'a' | 'b'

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
  { key: 'diff',     label: 'Protein seq diff', tooltip: 'Protein sequence differences between the two transcripts', numeric: true },
  { key: 'hgnc_id',  label: 'HGNC ID',        tooltip: 'HGNC identifier', numeric: false },
  { key: 'oncokb',   label: 'OncoKB',         tooltip: 'OncoKB variants curated on this gene', numeric: true },
  { key: 'hotspots', label: 'Hotspots',       tooltip: 'Cancer hotspot variants', numeric: true },
  { key: 'clinvar',  label: 'ClinVar P/LP',   tooltip: 'Pathogenic + likely pathogenic ClinVar variants', numeric: true },
  { key: 'germline', label: 'Germline intronic', tooltip: 'Germline intronic variants (GRCh37)', numeric: true },
]
const DEFAULT_VISIBLE: ColumnKey[] = ['txA', 'txB', 'diff']

// Short labels for the warning pills. Anything not listed falls back to its code with
// underscores replaced, so a new warning type never shows a wrong label.
const WARNING_PILL: Record<string, string> = {
  oncokb_position_shift:     'OncoKB position shift',
  oncokb_unlocatable:        'OncoKB unplaceable',
  oncokb_frame_disagreement: 'OncoKB frame mismatch',
  retired_transcript:        'Withdrawn transcript',
  wrong_assembly_transcript: 'Wrong assembly',
  version_not_in_assembly:   'Version substituted',
  lift_failed:               'No GRCh38 lift',
}

interface Row {
  gene:     IndexGene
  idA:      string
  idB:      string
  maneA:    ManeStatus
  maneB:    ManeStatus
  diff:     number | null
  status:   'same' | 'different' | 'only-a' | 'only-b' | 'neither'
}

/**
 * Does switching from A to B change how an annotation sits on the transcript?
 *
 * Each transcript carries its [preserved, shifted, lost] profile measured against the
 * clinical GRCh37 protein, so "the switch moves something" is simply the two profiles
 * disagreeing. That is cheap to evaluate for every gene and needs no per-pair precompute.
 */
function matchesAnnotation(row: Row, filter: string): boolean {
  const a = row.gene.tx?.[stripMark(row.idA)]
  const b = row.gene.tx?.[stripMark(row.idB)]
  if (!a || !b) return false
  const ia = stripMark(row.idA), ib = stripMark(row.idB)
  switch (filter) {
    case 'oncokb': {
      const c = comparePlacements(row.gene.ok_pos?.[ia], row.gene.ok_pos?.[ib])
      return c.shifted > 0 || c.lost > 0
    }
    case 'hotspots': {
      const c = comparePlacements(row.gene.hs_pos?.[ia], row.gene.hs_pos?.[ib])
      return c.shifted > 0 || c.lost > 0
    }
    case 'clinvar-loss': return b.cv < a.cv
    case 'clinvar-gain': return b.cv > a.cv
    default:             return true
  }
}

function statusOf(idA: string, idB: string, diff: number | null): Row['status'] {
  if (!idA && !idB) return 'neither'
  if (idA && !idB) return 'only-a'
  if (!idA && idB) return 'only-b'
  // Compared at full version: the same accession at two versions can be two proteins.
  if (sameTranscript(idA, idB)) return 'same'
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

function TranscriptCell({ id, mane }: { id: string; mane?: ManeStatus }) {
  if (!id) return <span className="text-gray-400">—</span>
  const mark = versionMark(id)
  return (
    <span className="inline-flex items-center gap-1 whitespace-nowrap">
      <span className="font-mono text-xs">{stripMark(id)}</span>
      {mark && (
        <span
          className={mark === '!' ? 'text-red-500' : 'text-amber-500'}
          title={markTooltip(mark)}
        >{mark}</span>
      )}
      {mane && (
        <span
          title={maneLabel(mane)}
          className={`rounded px-1 py-0.5 text-[9px] font-semibold ${
            mane === 'mane_select'
              ? 'bg-emerald-100 text-emerald-800'
              : 'bg-sky-100 text-sky-800'}`}
        >{mane === 'mane_select' ? 'MANE Select' : 'MANE Plus Clinical'}</span>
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
  if (sameTranscript(idA, idB)) return 'Both lists choose the same transcript.'
  if (diff === 0) return 'Different transcript ids but an identical protein — nothing shifts.'
  if (diff === null) return 'The two proteins could not be compared.'

  const bits: string[] = []
  if (diff !== null) bits.push(`${diff} protein sequence difference${diff === 1 ? '' : 's'}`)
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
      if (!idA && !idB) continue
      const diff = pairDiff(gene, idA, idB)
      out.push({
        gene, idA, idB, diff,
        maneA: gene.mane?.[stripMark(idA)] ?? null,
        maneB: gene.mane?.[stripMark(idB)] ?? null,
        status: statusOf(idA, idB, diff),
      })
    }
    return out
  }, [data, listA, listB])

  const counts = useMemo(() => ({
    union: rows.length,
    a: rows.filter(r => r.idA).length,
    b: rows.filter(r => r.idB).length,
  }), [rows])

  // Default to the smaller list: it is the one whose genes are all comparable, so it
  // avoids a table dominated by rows that exist on one side only.
  const defaultScope: Scope = counts.a === 0 || counts.b === 0
    ? 'union'
    : counts.a <= counts.b ? 'a' : 'b'
  const scope = (params.get('scope') as Scope | null) ?? defaultScope

  const scoped = useMemo(() => {
    if (scope === 'a') return rows.filter(r => r.idA)
    if (scope === 'b') return rows.filter(r => r.idB)
    return rows
  }, [rows, scope])

  // Status chips and the MANE chips are filters, not just counters.
  const statusFilter = params.get('status') as Row['status'] | null
  const maneFilter = params.get('mane')   // 'a:mane' | 'a:not' | 'b:mane' | 'b:not'
  // 'oncokb' | 'hotspots' | 'clinvar-loss' | 'clinvar-gain'
  const annoFilter = params.get('anno')
  const narrowed = useMemo(() => {
    let out = scoped
    if (statusFilter) out = out.filter(r => r.status === statusFilter)
    if (maneFilter) {
      const [side, want] = maneFilter.split(':')
      out = out.filter(r => {
        const m = side === 'a' ? r.maneA : r.maneB
        return want === 'mane' ? !!m : !m
      })
    }
    if (annoFilter) out = out.filter(r => matchesAnnotation(r, annoFilter))
    return out
  }, [scoped, statusFilter, maneFilter, annoFilter])

  const filtered = useMemo(() => {
    const q = search.trim().toLowerCase()
    if (!q) return narrowed
    return narrowed.filter(r =>
      r.gene.gene.toLowerCase().includes(q)
      || r.gene.hgnc_id.toLowerCase().includes(q)
      || r.idA.toLowerCase().includes(q)
      || r.idB.toLowerCase().includes(q))
  }, [narrowed, search])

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

  const activeFilters = (statusFilter ? 1 : 0) + (maneFilter ? 1 : 0) + (annoFilter ? 1 : 0)
  const summary = scoped.reduce((acc, r) => { acc[r.status]++; return acc },
    { same: 0, different: 0, 'only-a': 0, 'only-b': 0, neither: 0 } as Record<Row['status'], number>)

  return (
    <div className="flex flex-col flex-1 overflow-hidden">
      <CanonicalPickFlow />

      {/* Row 1: the two isoform lists, side by side */}
      <div className="flex flex-wrap items-end gap-4 border-b bg-white px-4 py-3">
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
      </div>

      {/* Row 2: gene set and filters */}
      <div className="flex flex-wrap items-end gap-3 px-4 py-3 border-b bg-white">
        <div className="flex flex-wrap items-end gap-3">
          {/* Gene set: which side of the comparison to list */}
          <div className="flex flex-col gap-1">
            <span className="text-xs font-medium text-gray-600">Gene set</span>
            <div className="inline-flex overflow-hidden rounded border">
              {([
                ['a', `A only (${counts.a})`],
                ['b', `B only (${counts.b})`],
                ['union', `A + B (${counts.union})`],
              ] as [Scope, string][]).map(([key, label]) => (
                <button
                  key={key}
                  onClick={() => update({ scope: key === defaultScope ? null : key })}
                  className={`px-2 py-1 text-xs ${scope === key
                    ? 'bg-blue-600 text-white'
                    : 'bg-white text-gray-600 hover:bg-gray-50'}`}
                >{label}</button>
              ))}
            </div>
          </div>

          {/* Filters, grouped and visibly bounded so they read as controls */}
          <fieldset className="rounded border border-gray-300 px-2 pb-1.5 pt-0">
            <legend className="px-1 text-[11px] font-medium text-gray-500">
              Filters{activeFilters > 0 && (
                <span className="ml-1 rounded-full bg-blue-600 px-1.5 text-[10px] text-white">
                  {activeFilters}
                </span>
              )}
            </legend>
            <div className="flex flex-wrap items-center gap-x-3 gap-y-1">
              <div className="flex items-center gap-1">
                <span className="text-[11px] text-gray-500">Status</span>
                {(['same', 'different', 'only-a', 'only-b'] as const).map(st =>
                  summary[st] ? (
                    <button
                      key={st}
                      onClick={() => update({ status: statusFilter === st ? null : st })}
                      title={statusFilter === st ? 'Click to clear' : 'Click to filter'}
                      className={`rounded px-1.5 py-0.5 text-xs hover:brightness-95 ${STATUS_STYLE[st]} ${
                        statusFilter === st ? 'ring-2 ring-gray-600' : ''}`}
                    >{STATUS_LABEL[st]} {summary[st]}</button>
                  ) : null)}
              </div>

              <div className="flex items-center gap-1 border-l pl-3">
                <span className="text-[11px] text-gray-500">MANE</span>
                {([
                  ['a:mane', 'A is MANE'], ['a:not', 'A is not MANE'],
                  ['b:mane', 'B is MANE'], ['b:not', 'B is not MANE'],
                ] as [string, string][]).map(([key, label]) => (
                  <button
                    key={key}
                    onClick={() => update({ mane: maneFilter === key ? null : key })}
                    title={maneFilter === key ? 'Click to clear' : 'Click to filter'}
                    className={`rounded border px-1.5 py-0.5 text-xs hover:bg-gray-50 ${
                      maneFilter === key
                        ? 'border-emerald-600 bg-emerald-600 text-white'
                        : 'border-gray-300 bg-white text-gray-700'}`}
                  >{label}</button>
                ))}
              </div>

              <div className="flex items-center gap-1 border-l pl-3">
                <span className="text-[11px] text-gray-500">Annotation</span>
                {([
                  ['oncokb', 'OncoKB shift'],
                  ['hotspots', 'Hotspot shift'],
                  ['clinvar-loss', 'ClinVar loss'],
                  ['clinvar-gain', 'ClinVar gain'],
                ] as [string, string][]).map(([key, label]) => (
                  <button
                    key={key}
                    onClick={() => update({ anno: annoFilter === key ? null : key })}
                    title={annoFilter === key ? 'Click to clear' : 'Click to filter'}
                    className={`rounded border px-1.5 py-0.5 text-xs hover:bg-gray-50 ${
                      annoFilter === key
                        ? 'border-amber-600 bg-amber-600 text-white'
                        : 'border-gray-300 bg-white text-gray-700'}`}
                  >{label}</button>
                ))}
              </div>

              {activeFilters > 0 && (
                <button
                  onClick={() => update({ status: null, mane: null, anno: null })}
                  className="rounded border border-gray-400 bg-white px-1.5 py-0.5 text-xs hover:bg-gray-50"
                >Clear</button>
              )}
            </div>
          </fieldset>

        </div>

        <div className="ml-auto pb-1 text-xs text-gray-600">
          <span className="font-medium">{sorted.length}</span> genes
        </div>

      </div>

      {/* Row 3: search and column visibility */}
      <div className="flex flex-wrap items-end gap-3 border-b bg-white px-4 py-3">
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
      </div>

      <div className="flex-1 overflow-auto">
        <table className="min-w-full text-sm border-collapse">
          <thead className="sticky top-0 bg-gray-50 border-b z-10">
            <tr>
              {header('gene', 'Gene')}
              {header('role', 'Gene Type', 'OncoKB gene type: oncogene / tumour suppressor')}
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
                    <a
                      href={`#/gene/${encodeURIComponent(g.gene)}?a=${listA}&b=${listB}`}
                      target="_blank"
                      rel="noreferrer"
                      className="font-medium text-blue-700 hover:underline"
                    >
                      {g.gene}
                    </a>
                  </td>
                  <td className="px-3 py-1.5 text-xs text-gray-700">{g.role || '—'}</td>
                  {visible.has('txA') && <td className="px-3 py-1.5"><TranscriptCell id={row.idA} mane={row.maneA} /></td>}
                  {visible.has('txB') && <td className="px-3 py-1.5"><TranscriptCell id={row.idB} mane={row.maneB} /></td>}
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
                    {(() => {
                      const ia = stripMark(row.idA), ib = stripMark(row.idB)
                      const changes = annotationChanges(
                        g.tx?.[ia], g.tx?.[ib],
                        { a: g.ok_pos?.[ia], b: g.ok_pos?.[ib] },
                        { a: g.hs_pos?.[ia], b: g.hs_pos?.[ib] })
                      return changes.length > 0 && (
                        <div className="mb-1 flex flex-wrap gap-1">
                          {changes.map(c => (
                            <span
                              key={c.code}
                              title={c.text}
                              className={`rounded px-1.5 py-0.5 text-[10px] font-medium ${
                                c.code.endsWith('_loss') && c.code !== 'clinvar_loss'
                                  ? 'bg-red-100 text-red-800'
                                  : c.code === 'clinvar_loss' ? 'bg-red-100 text-red-800'
                                  : c.code === 'clinvar_gain' ? 'bg-emerald-100 text-emerald-800'
                                  : 'bg-amber-100 text-amber-800'}`}
                            >{c.label} {c.count}</span>
                          ))}
                        </div>
                      )
                    })()}
                    {warningsFor(g.warnings ?? [], [row.idA, row.idB], false).length > 0 && (
                      <div className="mb-1 flex flex-wrap gap-1">
                        {warningsFor(g.warnings ?? [], [row.idA, row.idB], false).map((w, i) => (
                          <span
                            key={i}
                            title={w.text}
                            className={`rounded px-1.5 py-0.5 text-[10px] font-medium ${
                              w.level === 'high' ? 'bg-red-100 text-red-800'
                                : w.level === 'medium' ? 'bg-amber-100 text-amber-800'
                                : 'bg-gray-100 text-gray-600'}`}
                          >
                            {WARNING_PILL[w.code] ?? w.code.replace(/_/g, ' ')}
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
