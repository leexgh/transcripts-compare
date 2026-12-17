import React, { Fragment, useMemo } from 'react'
import { useParams, useSearchParams, Link } from 'react-router-dom'
import { useVisualizerIndex, useGeneShard } from '../hooks/useVisualizer'
import GeneBrowser from './GeneBrowser'
import SequenceCompare from './SequenceCompare'
import {
  pickFor, pairDiff, stripMark, versionMark, sameTranscript, maneLabel, markTooltip,
  WARNING_STYLE, exonsOn38, warningsFor, annotationChanges,
  SOURCE_ANNOTATION_CODES,
  type TranscriptRecord, type GeneShard, type IndexGene, type Warning,
} from '../lib/visualizer'

const DEFAULT_A = 'mskcc_isoform_grch38'
const DEFAULT_B = 'lv7_dmp_isoform'

function TxBadge({ t }: { t: TranscriptRecord }) {
  const mark = versionMark(t.id)
  return (
    <span className="inline-flex items-center gap-1">
      <span className="font-mono text-xs">{stripMark(t.id)}</span>
      {mark && (
        <span className={mark === '!' ? 'text-red-500' : 'text-amber-500'}
              title={markTooltip(mark, t.assembly)}>{mark}</span>
      )}
      {t.mane ? (
        <span className={`rounded px-1.5 py-0.5 text-[10px] font-semibold ${
          t.mane === 'mane_select'
            ? 'bg-emerald-100 text-emerald-800'
            : 'bg-sky-100 text-sky-800'}`}>
          {maneLabel(t.mane)}
        </span>
      ) : t.mane_other_version ? (
        <span
          title={`This accession is ${maneLabel(t.mane_other_version)} in MANE v1.2, but at a different version`}
          className="rounded bg-gray-100 px-1.5 py-0.5 text-[10px] font-medium text-gray-600"
        >{maneLabel(t.mane_other_version)} (other version)</span>
      ) : null}
      <span className="rounded bg-gray-100 px-1.5 py-0.5 text-[10px] text-gray-600">
        {t.assembly}
      </span>
    </span>
  )
}

/** Count annotations that fall inside a transcript's exons, for the side-by-side table. */
function annotationsIn(shard: GeneShard, t: TranscriptRecord | undefined) {
  if (!t) return { clinvar: 0, oncokb: 0, hotspots: 0, germline: 0 }
  const exons = exonsOn38(t)
  const inExon = (p: number) => exons.some(([s, e]) => p >= s && p <= e)
  const cv = shard.annotations.clinvar
  let clinvar = 0
  for (let i = 0; i < cv.pos.length; i++) {
    if ((cv.cls[i] === 'pathogenic' || cv.cls[i] === 'likely_pathogenic') && inExon(cv.pos[i])) {
      clinvar++
    }
  }
  // Counted by where the annotation actually lands, not by whether its GRCh37 number
  // happens to fit inside this transcript. The length test over-counted on 1,057 of
  // 3,597 transcripts: WHR1's D89 sits in an exon 1 that NM_004197.2 removed, yet 89 is
  // still <= its 254 residues, so the row claimed a hotspot the row below called lost.
  const oncokb = shard.annotations.oncokb.filter(
    v => v.placed?.[t.id] != null).length
  const hotspots = shard.annotations.hotspots.filter(
    h => h.placed?.[t.id] != null).length
  const germline = shard.annotations.germline_intronic.filter(
    v => v.start !== null && t.tx_start !== null && t.tx_end !== null
      && v.start >= t.tx_start && v.start <= t.tx_end).length
  return { clinvar, oncokb, hotspots, germline }
}

type Movement = { preserved: number; shifted: number; lost: number; allele: number; total: number }
/** One transcript measured against the GRCh37 curated locations, for each of A and B. */
type TranscriptProfile = { a?: TxMoves; b?: TxMoves }
type TxMoves = { ok: Movement; hs: Movement }

/** The index stores [preserved, shifted, lost] per transcript; total is their sum. */
function toMovement(counts: number[] | undefined): Movement {
  // [preserved, shifted, lost, allele] -- the fourth bucket keeps the codon number but
  // carries a different reference residue there.
  const [preserved = 0, shifted = 0, lost = 0, allele = 0] = counts ?? []
  return { preserved, shifted, lost, allele, total: preserved + shifted + lost + allele }
}
function txMoves(entry: { ok: number[]; hs: number[] } | undefined): TxMoves | undefined {
  return entry ? { ok: toMovement(entry.ok), hs: toMovement(entry.hs) } : undefined
}

interface Metric {
  label: string
  a:     string | number
  b:     string | number
  differs: boolean
}

function buildMetrics(
  shard: GeneShard, a: TranscriptRecord | undefined, b: TranscriptRecord | undefined,
  diff: number | null, profile: TranscriptProfile, aaOffset: number,
): Metric[] {
  const ca = annotationsIn(shard, a), cb = annotationsIn(shard, b)
  const v = (t: TranscriptRecord | undefined, key: keyof TranscriptRecord) =>
    t ? (t[key] ?? '—') as string | number : '—'
  const rows: Metric[] = [
    { label: aaOffset ? 'Protein length (aa, Met–Ter)' : 'Protein length (aa)',
      a: a?.protein_length ? a.protein_length + aaOffset : '—',
      b: b?.protein_length ? b.protein_length + aaOffset : '—', differs: false },
    { label: 'Protein differences', a: diff ?? '—', b: diff ?? '—', differs: !!diff },
    { label: 'Exon count', a: v(a, 'exon_count'), b: v(b, 'exon_count'), differs: false },
    { label: 'CDS length (bp)', a: v(a, 'cds_length'), b: v(b, 'cds_length'), differs: false },
    { label: 'Codons (incl. stop)', a: v(a, 'codon_count'), b: v(b, 'codon_count'), differs: false },
    { label: "5′ UTR length (bp)", a: v(a, 'utr5_length'), b: v(b, 'utr5_length'), differs: false },
    { label: "3′ UTR length (bp)", a: v(a, 'utr3_length'), b: v(b, 'utr3_length'), differs: false },
    { label: 'OncoKB variants on transcript', a: ca.oncokb, b: cb.oncokb, differs: false },
    { label: 'Cancer hotspots on transcript', a: ca.hotspots, b: cb.hotspots, differs: false },
    { label: 'ClinVar P/LP in exons', a: ca.clinvar, b: cb.clinvar, differs: false },
    { label: 'Germline intronic in span', a: ca.germline, b: cb.germline, differs: false },
    { label: 'GTEx expression', a: gtexLabel(a), b: gtexLabel(b), differs: false },
    { label: 'Annotation release', a: v(a, 'model_release'), b: v(b, 'model_release'),
      differs: false },
  ]
  for (const row of rows) {
    if (row.label === 'Protein differences') continue
    row.differs = row.a !== '—' && row.b !== '—' && String(row.a) !== String(row.b)
  }
  // Each column is that transcript measured against the GRCh37 curated location: how
  // many of these annotations would need a new position number if this transcript were
  // the one in use. Both columns answer the same question about a fixed baseline, so a
  // GRCh37 clinical transcript normally reads "all unchanged" and a GRCh38 one does not.
  const against = (m: Movement | undefined) => {
    if (!m || m.total === 0) return '—'
    if (!m.shifted && !m.lost && !m.allele) return `all ${m.total} unchanged`
    return [m.shifted ? `${m.shifted} shifted` : '',
            m.lost ? `${m.lost} lost` : '',
            m.allele ? `${m.allele} different residue` : '']
      .filter(Boolean).join(', ') + ` of ${m.total}`
  }
  const push = (label: string, key: 'ok' | 'hs') => {
    const ma = profile.a?.[key], mb = profile.b?.[key]
    rows.push({
      label, a: against(ma), b: against(mb),
      differs: (ma?.shifted ?? 0) + (ma?.lost ?? 0) + (ma?.allele ?? 0)
               !== (mb?.shifted ?? 0) + (mb?.lost ?? 0) + (mb?.allele ?? 0),
    })
  }
  push('OncoKB variants moved (based on GRCh37 OncoKB)', 'ok')
  push('Cancer hotspots moved (based on GRCh37 cancer hotspots)', 'hs')
  return rows
}

function PositionTable({ title, rows, labelA, labelB, buildA, buildB, extraHeader, aaA, aaB }: {
  title: string
  rows: { name: string; extra: string; a: number | null; b: number | null }[]
  labelA: string
  labelB: string
  buildA?: string
  buildB?: string
  extraHeader: string
  /** Each transcript's length under the page's AA convention, shown beside the
   *  column it numbers against -- a stop-codon hotspot at 418 only makes sense
   *  once you can see the protein is 417 aa, or 418 counting the terminator. */
  aaA?: number | null
  aaB?: number | null
}) {
  const moved = rows.filter(r => r.a !== r.b)
  if (!moved.length) return null
  return (
    <div className="mt-2 max-h-72 overflow-auto rounded border border-gray-200">
      <table className="w-full text-xs">
        <thead className="sticky top-0 bg-gray-50 text-left text-gray-600">
          <tr>
            <th className="px-2 py-1 font-medium">{title}</th>
            <th className="px-2 py-1 font-medium">
              Position on {labelA}
              {buildA && <span className="ml-1 font-normal text-gray-500">
                ({buildA}{aaA ? `, ${aaA} aa` : ''})
              </span>}
            </th>
            <th className="px-2 py-1 font-medium">
              Position on {labelB}
              {buildB && <span className="ml-1 font-normal text-gray-500">
                ({buildB}{aaB ? `, ${aaB} aa` : ''})
              </span>}
            </th>
            <th className="px-2 py-1 font-medium">{extraHeader}</th>
          </tr>
        </thead>
        <tbody>
          {moved.map((r, i) => (
            <tr key={i} className="border-t border-gray-100">
              <td className="px-2 py-1 font-mono">{r.name}</td>
              <td className="px-2 py-1 tabular-nums">
                {r.a === null ? <span className="text-red-600">absent</span> : r.a}
              </td>
              <td className="px-2 py-1 font-semibold tabular-nums">
                {r.b === null ? <span className="text-red-600">absent</span> : r.b}
              </td>
              <td className="px-2 py-1 text-gray-600">{r.extra || '—'}</td>
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  )
}


/** GTEx as a rank within the gene, which is what the comparison actually turns on. */
function gtexLabel(t: TranscriptRecord | undefined): string {
  if (!t) return '—'
  if (!t.gtex) return 'Not quantified'
  const { mean, rank, gene_transcripts_in_gtex, gene_top_mean } = t.gtex
  if (!rank) return `${mean.toFixed(2)} TPM`
  const ordinal = rank === 1 ? 'highest'
    : rank === 2 ? '2nd highest'
    : rank === 3 ? '3rd highest'
    : `${rank}th highest`
  const top = gene_top_mean !== null && gene_top_mean !== undefined && rank !== 1
    ? ` (top is ${gene_top_mean.toFixed(2)})` : ''
  return `${mean.toFixed(2)} TPM — ${ordinal} of `
    + `${gene_transcripts_in_gtex} transcripts GTEx reports for this gene${top}`
}

/** One short paragraph: what changes going from A to B. */
/** One scannable fact. `alert` marks the ones a reader should not skim past. */
type SummaryLine = { label: string; text: string; alert?: boolean }
type Summary = { headline?: string; lines: SummaryLine[] }

function buildSummary(
  shard: GeneShard, a: TranscriptRecord | undefined, b: TranscriptRecord | undefined,
  diff: number | null, profile: TranscriptProfile,
): Summary {
  if (!a || !b) {
    return { headline: 'Only one of the two lists has a transcript for this gene, so there is nothing to compare.', lines: [] }
  }
  if (sameTranscript(a.id, b.id)) {
    return { headline: 'Both lists choose the same transcript — nothing changes.', lines: [] }
  }

  const lines: SummaryLine[] = []
  lines.push({
    label: 'Protein',
    text: diff === 0 ? 'identical'
      : diff !== null ? `${diff} protein sequence differ`
      : 'could not be compared',
    alert: !!diff,
  })

  // Both sides measured against the same fixed baseline -- the GRCh37 curated location --
  // so the two phrases are directly comparable and neither depends on the other.
  const side = (name: string, m: Movement | undefined) => {
    if (!m || !m.total) return `${name} —`
    const one = m.total === 1
    if (!m.shifted && !m.lost && !m.allele) {
      return `${name} keeps ${one ? 'it' : `all ${m.total}`}`
    }
    const bits = [m.shifted ? `shifts ${one ? 'it' : m.shifted}` : '',
                  m.lost ? `loses ${one ? 'it' : m.lost}` : '',
                  m.allele ? (one ? 'has a different residue there'
                                    : `has a different residue at ${m.allele}`) : '',
                 ].filter(Boolean)
    return `${name} ${bits.join(', ')}${one ? '' : ` of ${m.total}`}`
  }
  const annotation = (key: 'ok' | 'hs', label: string) => {
    const ma = profile.a?.[key], mb = profile.b?.[key]
    const total = ma?.total || mb?.total || 0
    if (!total) return
    lines.push({
      label, text: `${side('A', ma)} · ${side('B', mb)}`,
      alert: !!((ma?.shifted ?? 0) + (ma?.lost ?? 0) + (mb?.shifted ?? 0) + (mb?.lost ?? 0)),
    })
  }
  annotation('ok', 'OncoKB')
  annotation('hs', 'Hotspots')

  if (a.exon_count !== b.exon_count) {
    lines.push({ label: 'Exons', text: `${a.exon_count} → ${b.exon_count}`, alert: true })
  }

  // ClinVar is counted inside each transcript's exons, so the delta is gain or loss of
  // pathogenic variants that the transcript actually covers.
  const ca = annotationsIn(shard, a), cb = annotationsIn(shard, b)
  if (ca.clinvar !== cb.clinvar) {
    const delta = cb.clinvar - ca.clinvar
    lines.push({
      label: 'ClinVar P/LP',
      text: `${ca.clinvar} → ${cb.clinvar} (${delta > 0 ? '+' : ''}${delta} in B's exons)`,
      alert: delta < 0,
    })
  } else if (ca.clinvar) {
    lines.push({ label: 'ClinVar P/LP', text: `both cover ${ca.clinvar}` })
  }

  const rank = b.gtex?.rank, gtexTotal = b.gtex?.gene_transcripts_in_gtex
  if (rank && gtexTotal) {
    const ordinal = rank === 1 ? 'highest'
      : rank === 2 ? '2nd highest'
      : rank === 3 ? '3rd highest'
      : `${rank}th highest`
    lines.push({ label: 'GTEx', text: `B is ${ordinal} of ${gtexTotal} transcripts` })
  } else if (!b.gtex) {
    lines.push({ label: 'GTEx', text: 'B is not quantified' })
  }
  return { headline: undefined, lines }
}

export default function GenePage() {
  const { gene } = useParams<{ gene: string }>()
  const [params, setParams] = useSearchParams()
  const listA = params.get('a') ?? DEFAULT_A
  const listB = params.get('b') ?? DEFAULT_B
  // The clinical convention counts the whole translated reading frame, initiator Met
  // through terminator. Protein records already include the Met, so this adds exactly
  // one residue for the stop. Kept in the URL so a link carries the convention with it.
  const withTer = params.get('aa') === 'ter'
  const aaOffset = withTer ? 1 : 0

  const { data: index } = useVisualizerIndex()
  const { data: shard, loading, error } = useGeneShard(gene)

  const indexGene = useMemo(
    () => index?.genes.find(g => g.gene === gene), [index, gene])

  const { txA, txB, ordered } = useMemo(() => {
    if (!shard) return { txA: undefined, txB: undefined, ordered: [] as TranscriptRecord[] }
    const find = (key: string) => {
      const id = indexGene ? pickFor(indexGene, key) : ''
      // Matched on the exact versioned id. Matching on the accession alone returns
      // whichever assembly's record comes first, which for a gene like MYD88 is the
      // wrong protein entirely.
      return id ? shard.transcripts.find(t => sameTranscript(t.id, id)) : undefined
    }
    const a = find(listA), b = find(listB)
    const chosen = [a, b].filter(Boolean) as TranscriptRecord[]
    return { txA: a, txB: b, ordered: [...chosen, ...shard.transcripts.filter(t => !chosen.includes(t))] }
  }, [shard, indexGene, listA, listB])

  const hotspotRecords = shard?.annotations.hotspots ?? []

  if (loading) return <div className="flex-1 p-8 text-center text-gray-500">Loading {gene}…</div>
  if (error)   return <div className="flex-1 p-8 text-center text-red-600">Error: {error}</div>
  if (!shard)  return null

  const labelOf = (key: string) => index?.meta.lists.find(l => l.key === key)?.label ?? key
  const diff = indexGene && txA && txB ? pairDiff(indexGene, txA.id, txB.id) : null
  // Each transcript against the GRCh37 curated locations, which is the baseline both the
  // summary and the comparison table report -- so they cannot disagree.
  const profile: TranscriptProfile = {
    a: txMoves(indexGene?.tx?.[stripMark(txA?.id ?? '')]),
    b: txMoves(indexGene?.tx?.[stripMark(txB?.id ?? '')]),
  }
  const metrics = buildMetrics(shard, txA, txB, diff, profile, aaOffset)
  const summary = buildSummary(shard, txA, txB, diff, profile)
  const highlight = new Set([txA?.base, txB?.base].filter(Boolean) as string[])
  // Scoped to the two selected transcripts. HDAC7, for example, has a wrong-assembly
  // transcript that only one isoform list names; showing it while comparing two other
  // transcripts would be noise.
  const allWarnings = warningsFor(shard.warnings ?? [], [txA?.id, txB?.id])
  // Split: what changes between A and B, versus what is simply true of the source data.
  const warnings: Warning[] = allWarnings.filter(w => !SOURCE_ANNOTATION_CODES.has(w.code))
  const sourceNotes: Warning[] = allWarnings.filter(w => SOURCE_ANNOTATION_CODES.has(w.code))
  // What actually changes between the two selected transcripts. Identical transcripts
  // produce an empty list, which is why this is derived here rather than precomputed.
  const changes = (txA && txB && indexGene)
    ? annotationChanges(indexGene.tx?.[stripMark(txA.id)],
                        indexGene.tx?.[stripMark(txB.id)])
    : []
  const shifts = (shard.oncokb_shifts ?? []).filter(s => s.outcome !== 'preserved')

  return (
    <div className="flex-1 overflow-auto bg-gray-50">
      <div className="mx-auto max-w-[1500px] p-4 space-y-4">
        <div className="flex items-start gap-4">
          <Link to={`/?a=${listA}&b=${listB}`} className="text-sm text-blue-700 hover:underline">
            ← Back to table
          </Link>
          <div className="flex-1">
            <h1 className="text-xl font-bold text-gray-900">
              {shard.gene}
              {shard.role && (
                <span className="ml-2 rounded bg-gray-200 px-2 py-0.5 text-xs font-medium text-gray-700">
                  {shard.role}
                </span>
              )}
            </h1>
            <p className="text-xs text-gray-500">
              {shard.hgnc_id} · {shard.ensembl_gene_id} · chr{shard.locus.chrom}
            </p>
          </div>
        </div>

        {/* ---------- Summary ---------- */}
        <section className="rounded border bg-white p-3">
          <div className="flex flex-wrap items-center justify-between gap-2">
            <h2 className="text-sm font-semibold text-gray-800">Summary</h2>
            <label className="flex cursor-pointer items-center gap-1.5 text-xs text-gray-700"
                   title="Clinical convention: count the whole reading frame, initiator Met through terminator. Protein records already include the Met, so this adds one residue for the stop codon.">
              <input
                type="checkbox"
                className="h-3.5 w-3.5"
                checked={withTer}
                onChange={ev => {
                  const next = new URLSearchParams(params)
                  if (ev.target.checked) next.set('aa', 'ter')
                  else next.delete('aa')
                  setParams(next, { replace: true })
                }}
              />
              AA length includes MET and TER
            </label>
          </div>
          <div className="mt-1 rounded border-l-4 border-blue-500 bg-blue-50 px-3 py-2 text-sm text-gray-900">
            {summary.headline && <p className="font-medium">{summary.headline}</p>}
            {summary.lines.length > 0 && (
              <dl className="grid grid-cols-[7.5rem_1fr] gap-x-3 gap-y-1">
                {summary.lines.map(l => (
                  <Fragment key={l.label}>
                    <dt className="text-gray-600">{l.label}</dt>
                    <dd className={l.alert ? 'font-semibold text-amber-900' : 'text-gray-900'}>
                      {l.text}
                    </dd>
                  </Fragment>
                ))}
              </dl>
            )}
          </div>

          <table className="mt-3 w-full text-xs">
            <thead>
              <tr className="border-b text-left text-gray-600">
                <th className="py-1 pr-3 font-medium">Metric</th>
                <th className="py-1 pr-3 font-medium">
                  A · {labelOf(listA)}
                  {txA && <span className="ml-1 font-mono font-normal text-gray-500">{stripMark(txA.id)}</span>}
                  {txA && <span className="ml-1 font-normal text-gray-500">({txA.assembly})</span>}
                </th>
                <th className="py-1 pr-3 font-medium">
                  B · {labelOf(listB)}
                  {txB && <span className="ml-1 font-mono font-normal text-gray-500">{stripMark(txB.id)}</span>}
                  {txB && <span className="ml-1 font-normal text-gray-500">({txB.assembly})</span>}
                </th>
              </tr>
            </thead>
            <tbody>
              {metrics.map(m => (
                <tr key={m.label} className={`border-b last:border-0 ${m.differs ? 'bg-amber-50' : ''}`}>
                  <td className="py-1 pr-3 text-gray-700">{m.label}</td>
                  <td className={`py-1 pr-3 tabular-nums ${m.differs ? 'font-semibold text-amber-900' : ''}`}>{m.a}</td>
                  <td className={`py-1 pr-3 tabular-nums ${m.differs ? 'font-semibold text-amber-900' : ''}`}>{m.b}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </section>

        {shard.note && (listA === 'mskcc_isoform_grch38' || listB === 'mskcc_isoform_grch38') && (
          <div className="rounded border border-emerald-300 bg-emerald-50 p-3">
            <div className="text-xs font-semibold uppercase tracking-wide text-emerald-800">
              Curated note — isoform_overrides_at_mskcc_grch38
            </div>
            <p className="mt-1 text-sm text-emerald-900 leading-relaxed">{shard.note}</p>
          </div>
        )}

        {/* ---------- Cautions ---------- */}
        {(warnings.length > 0 || changes.length > 0) && (
          <section className="rounded border bg-white p-3">
            <h2 className="text-sm font-semibold text-gray-800">Annotation changes</h2>
            <ul className="mt-2 space-y-2">
              {changes.map(c => (
                <li key={c.code} className="rounded border border-gray-200 px-3 py-2 text-sm text-gray-800">
                  <span className="font-medium">{c.label}:</span> {c.text}
                  {(c.code === 'oncokb_shift' || c.code === 'oncokb_loss') && (
                    <PositionTable
                      title="OncoKB variant"
                      rows={shard.annotations.oncokb.map(v => ({
                        name: v.protein_change || v.alteration,
                        extra: v.oncogenicity || v.effect || '',
                        a: txA ? v.placed?.[txA.id] ?? null : null,
                        b: txB ? v.placed?.[txB.id] ?? null : null,
                      }))}
                      labelA={txA ? stripMark(txA.id) : 'A'}
                      labelB={txB ? stripMark(txB.id) : 'B'}
                      buildA={txA?.assembly}
                      buildB={txB?.assembly}
                      aaA={txA?.protein_length ? txA.protein_length + aaOffset : null}
                      aaB={txB?.protein_length ? txB.protein_length + aaOffset : null}
                      extraHeader="Oncogenicity"
                    />
                  )}
                  {(c.code === 'hotspot_shift' || c.code === 'hotspot_loss') && (
                    <PositionTable
                      title="Cancer hotspot"
                      rows={hotspotRecords.map(h => ({
                        name: h.residue,
                        extra: h.total_count ? `${h.total_count} tumours` : '',
                        a: txA ? h.placed?.[txA.id] ?? null : null,
                        b: txB ? h.placed?.[txB.id] ?? null : null,
                      }))}
                      labelA={txA ? stripMark(txA.id) : 'A'}
                      labelB={txB ? stripMark(txB.id) : 'B'}
                      buildA={txA?.assembly}
                      buildB={txB?.assembly}
                      aaA={txA?.protein_length ? txA.protein_length + aaOffset : null}
                      aaB={txB?.protein_length ? txB.protein_length + aaOffset : null}
                      extraHeader="Tumours"
                    />
                  )}
                </li>
              ))}
              {warnings.map((w, i) => (
                <li key={i} className="rounded border border-gray-200 px-3 py-2 text-sm text-gray-800">
                  {w.text}
                  {w.code === 'oncokb_position_shift' && shifts.length > 0 && (
                    <div className="mt-2 max-h-72 overflow-auto rounded border border-gray-200">
                      <table className="w-full text-xs">
                        <thead className="sticky top-0 bg-gray-50 text-left text-gray-600">
                          <tr>
                            <th className="px-2 py-1 font-medium">Variant</th>
                            <th className="px-2 py-1 font-medium">OncoKB position</th>
                            <th className="px-2 py-1 font-medium">New position</th>
                            <th className="px-2 py-1 font-medium">Oncogenicity</th>
                          </tr>
                        </thead>
                        <tbody>
                          {shifts.map((s, j) => (
                            <tr key={j} className="border-t border-gray-100">
                              <td className="px-2 py-1 font-mono">{s.change}</td>
                              <td className="px-2 py-1 tabular-nums">{s.from}</td>
                              <td className="px-2 py-1 tabular-nums font-semibold">
                                {s.to || <span className="text-red-600">lost</span>}
                              </td>
                              <td className="px-2 py-1 text-gray-600">{s.oncogenicity || '—'}</td>
                            </tr>
                          ))}
                        </tbody>
                      </table>
                    </div>
                  )}
                </li>
              ))}
            </ul>
          </section>
        )}

        {sourceNotes.length > 0 && (
          <section className="rounded border bg-white p-3">
            <h2 className="text-sm font-semibold text-gray-800">
              Notes on the source annotation
            </h2>
            <p className="mt-0.5 text-xs text-gray-500">
              True of the underlying data regardless of which transcripts are compared.
            </p>
            <ul className="mt-2 space-y-1.5">
              {sourceNotes.map((w, i) => (
                <li key={i} className="rounded border border-gray-200 px-3 py-2 text-sm text-gray-700">
                  {w.text}
                </li>
              ))}
            </ul>
          </section>
        )}

        <SequenceCompare
          aaOffset={aaOffset}
          transcripts={ordered}
          initialA={txA?.id}
          initialB={txB?.id}
        />

        <GeneBrowser shard={shard} transcripts={ordered} highlight={highlight}
                     aaOffset={aaOffset} />

        <details className="rounded border bg-white p-3">
          <summary className="cursor-pointer text-sm font-semibold text-gray-800">
            All transcripts referenced by any isoform list ({shard.transcripts.length})
          </summary>
          <table className="mt-2 w-full text-xs">
            <thead className="border-b text-left text-gray-600">
              <tr>
                <th className="py-1 pr-3">Transcript</th>
                <th className="py-1 pr-3">Lists</th>
                <th className="py-1 pr-3">Protein</th>
                <th className="py-1 pr-3">Exons</th>
                <th className="py-1 pr-3">GTEx mean</th>
              </tr>
            </thead>
            <tbody>
              {shard.transcripts.map(t => (
                <tr key={`${t.base}-${t.assembly}`} className="border-b last:border-0">
                  <td className="py-1 pr-3"><TxBadge t={t} /></td>
                  <td className="py-1 pr-3 text-gray-600">{t.lists.map(labelOf).join(', ')}</td>
                  <td className="py-1 pr-3">{t.protein_length ?? '—'}</td>
                  <td className="py-1 pr-3">{t.exon_count || '—'}</td>
                  <td className="py-1 pr-3">{t.gtex ? t.gtex.mean.toFixed(2) : '—'}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </details>
      </div>
    </div>
  )
}
