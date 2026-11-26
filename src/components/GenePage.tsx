import React, { useMemo } from 'react'
import { useParams, useSearchParams, Link } from 'react-router-dom'
import { useVisualizerIndex, useGeneShard } from '../hooks/useVisualizer'
import GeneBrowser from './GeneBrowser'
import {
  pickFor, pairDiff, baseId, stripMark, versionMark, maneLabel, markTooltip,
  WARNING_STYLE,
  type TranscriptRecord, type GeneShard, type IndexGene,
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
      {t.mane && (
        <span className="rounded bg-emerald-100 px-1.5 py-0.5 text-[10px] font-semibold text-emerald-800">
          {maneLabel(t.mane)}
        </span>
      )}
      <span className="rounded bg-gray-100 px-1.5 py-0.5 text-[10px] text-gray-600">
        {t.assembly}
      </span>
    </span>
  )
}

/** What a reader should check, derived from the evidence rather than hand-written. */
function buildFindings(
  shard: GeneShard, gene: IndexGene | undefined,
  a: TranscriptRecord | undefined, b: TranscriptRecord | undefined,
): { tone: 'warn' | 'info' | 'ok'; text: string }[] {
  const out: { tone: 'warn' | 'info' | 'ok'; text: string }[] = []
  if (!a || !b) {
    out.push({ tone: 'warn', text: 'One of the two lists has no transcript for this gene, so nothing can be compared.' })
    return out
  }
  const diff = gene ? pairDiff(gene, a.id, b.id) : null

  if (baseId(a.id) === baseId(b.id)) {
    out.push({ tone: 'ok', text: 'Both lists choose the same transcript — no difference to review.' })
  } else if (diff === 0) {
    out.push({ tone: 'ok', text: 'Different transcript ids but an identical protein sequence. Codon numbering is unchanged, so no annotation moves.' })
  } else if (diff !== null) {
    out.push({ tone: 'warn', text: `Protein sequences differ at ${diff} residue${diff === 1 ? '' : 's'}. Any annotation curated in one frame may be renumbered in the other.` })
  } else {
    out.push({ tone: 'warn', text: 'The two proteins could not be aligned — at least one transcript has no protein sequence on record.' })
  }

  if (a.protein_length && b.protein_length && a.protein_length !== b.protein_length) {
    out.push({ tone: 'info', text: `Lengths differ: ${stripMark(a.id)} is ${a.protein_length} aa, ${stripMark(b.id)} is ${b.protein_length} aa (${Math.abs(a.protein_length - b.protein_length)} aa apart).` })
  }
  if (a.exon_count && b.exon_count && a.exon_count !== b.exon_count) {
    out.push({ tone: 'info', text: `Exon counts differ: ${a.exon_count} vs ${b.exon_count}. Check the tracks for an exon present in only one transcript.` })
  }
  const utr = (t: TranscriptRecord) => `${t.utr5_length || '?'} / ${t.utr3_length || '?'}`
  if (utr(a) !== utr(b)) {
    out.push({ tone: 'info', text: `UTR lengths differ (5'/3'): ${utr(a)} vs ${utr(b)} bp.` })
  }

  const counts = shard.annotations
  if (counts.oncokb.length) {
    out.push({ tone: counts.oncokb.length && diff ? 'warn' : 'info',
      text: `${counts.oncokb.length} OncoKB variant${counts.oncokb.length === 1 ? '' : 's'} curated on this gene${diff ? ' — confirm each still lands on the same codon' : ''}.` })
  }
  if (counts.hotspots.length) {
    out.push({ tone: diff ? 'warn' : 'info',
      text: `${counts.hotspots.length} cancer hotspot record${counts.hotspots.length === 1 ? '' : 's'}${diff ? ' may be renumbered' : ''}.` })
  }
  if (counts.germline_intronic.length) {
    out.push({ tone: 'info', text: `${counts.germline_intronic.length} germline intronic variant${counts.germline_intronic.length === 1 ? '' : 's'} — enable that track and the non-coding view to see where they sit.` })
  }

  for (const t of [a, b]) {
    const frac = parseFloat(t.baitset_fraction)
    if (t.assembly === 'GRCh38' && !isNaN(frac) && frac < 1) {
      out.push({ tone: 'warn', text: `Baitset does not fully cover ${stripMark(t.id)}: ${(frac * 100).toFixed(1)}% of coding bases captured, ${t.baitset_exons_uncovered} exon(s) incomplete.` })
    }
    if (t.assembly === 'GRCh37' && t.lift_ok === false) {
      out.push({ tone: 'warn', text: `${stripMark(t.id)} could not be lifted to GRCh38, so it is not drawn on the shared axis.` })
    }
  }

  const ga = a.gtex?.mean, gb = b.gtex?.mean
  if (ga !== undefined && gb !== undefined && (ga > 0 || gb > 0)) {
    const [hi, lo] = ga >= gb ? [a, b] : [b, a]
    const hiV = Math.max(ga, gb), loV = Math.min(ga, gb)
    if (hiV > 0 && (loV === 0 || hiV / Math.max(loV, 0.01) > 2)) {
      out.push({ tone: 'info', text: `GTEx expression differs markedly: ${stripMark(hi.id)} at ${hiV.toFixed(2)} TPM vs ${stripMark(lo.id)} at ${loV.toFixed(2)} TPM (mean of tissue medians).` })
    }
  }
  return out
}

const TONE_STYLE = {
  warn: 'border-amber-300 bg-amber-50 text-amber-900',
  info: 'border-blue-200 bg-blue-50 text-blue-900',
  ok:   'border-emerald-200 bg-emerald-50 text-emerald-900',
}

export default function GenePage() {
  const { gene } = useParams<{ gene: string }>()
  const [params] = useSearchParams()
  const listA = params.get('a') ?? DEFAULT_A
  const listB = params.get('b') ?? DEFAULT_B

  const { data: index } = useVisualizerIndex()
  const { data: shard, loading, error } = useGeneShard(gene)

  const indexGene = useMemo(
    () => index?.genes.find(g => g.gene === gene),
    [index, gene])

  const { txA, txB, selected } = useMemo(() => {
    if (!shard) return { txA: undefined, txB: undefined, selected: [] as TranscriptRecord[] }
    const find = (key: string) => {
      const id = indexGene ? pickFor(indexGene, key) : ''
      if (!id) return undefined
      return shard.transcripts.find(t => t.base === baseId(id))
    }
    const a = find(listA), b = find(listB)
    const chosen = [a, b].filter(Boolean) as TranscriptRecord[]
    const rest = shard.transcripts.filter(t => !chosen.includes(t))
    return { txA: a, txB: b, selected: [...chosen, ...rest] }
  }, [shard, indexGene, listA, listB])

  if (loading) return <div className="flex-1 p-8 text-center text-gray-500">Loading {gene}…</div>
  if (error)   return <div className="flex-1 p-8 text-center text-red-600">Error: {error}</div>
  if (!shard)  return null

  const labelOf = (key: string) => index?.meta.lists.find(l => l.key === key)?.label ?? key
  const findings = buildFindings(shard, indexGene, txA, txB)
  const highlight = new Set([txA?.base, txB?.base].filter(Boolean) as string[])
  const audit = shard.audit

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

        <div className="grid gap-3 md:grid-cols-2">
          {[{ t: txA, key: listA, tag: 'A' }, { t: txB, key: listB, tag: 'B' }].map(({ t, key, tag }) => (
            <div key={tag} className="rounded border bg-white p-3">
              <div className="text-xs font-semibold uppercase tracking-wide text-gray-500">
                {tag} · {labelOf(key)}
              </div>
              {t ? (
                <>
                  <div className="mt-1"><TxBadge t={t} /></div>
                  <dl className="mt-2 grid grid-cols-2 gap-x-4 gap-y-1 text-xs text-gray-700">
                    <div><dt className="inline text-gray-500">Protein: </dt><dd className="inline">{t.protein_length ?? '—'} aa</dd></div>
                    <div><dt className="inline text-gray-500">Exons: </dt><dd className="inline">{t.exon_count || '—'}</dd></div>
                    <div><dt className="inline text-gray-500">5′ UTR: </dt><dd className="inline">{t.utr5_length || '—'} bp</dd></div>
                    <div><dt className="inline text-gray-500">3′ UTR: </dt><dd className="inline">{t.utr3_length || '—'} bp</dd></div>
                    <div><dt className="inline text-gray-500">CDS: </dt><dd className="inline">{t.cds_length || '—'} bp</dd></div>
                    <div><dt className="inline text-gray-500">Codons: </dt><dd className="inline">{t.codon_count || '—'}</dd></div>
                    <div><dt className="inline text-gray-500">GTEx mean: </dt><dd className="inline">{t.gtex ? `${t.gtex.mean.toFixed(2)} TPM` : 'not in GTEx'}</dd></div>
                    <div><dt className="inline text-gray-500">Baitset: </dt><dd className="inline">{t.baitset_fraction ? `${(parseFloat(t.baitset_fraction) * 100).toFixed(1)}%` : '—'}</dd></div>
                  </dl>
                </>
              ) : (
                <p className="mt-2 text-sm text-gray-500">No transcript in this list.</p>
              )}
            </div>
          ))}
        </div>

        {shard.note && (
          <div className="rounded border border-emerald-300 bg-emerald-50 p-3">
            <div className="text-xs font-semibold uppercase tracking-wide text-emerald-800">
              Curated note — isoform_overrides_at_mskcc_grch38
            </div>
            <p className="mt-1 text-sm text-emerald-900 leading-relaxed">{shard.note}</p>
          </div>
        )}

        {shard.warnings?.length > 0 && (
          <div>
            <h2 className="mb-2 text-sm font-semibold text-gray-800">Cautions</h2>
            <ul className="space-y-1.5">
              {shard.warnings.map((w, i) => (
                <li key={i} className={`rounded border px-3 py-2 text-sm ${WARNING_STYLE[w.level]}`}>
                  {w.text}
                </li>
              ))}
            </ul>
          </div>
        )}

        <div>
          <h2 className="mb-2 text-sm font-semibold text-gray-800">What to look at</h2>
          <ul className="space-y-1.5">
            {findings.map((f, i) => (
              <li key={i} className={`rounded border px-3 py-2 text-sm ${TONE_STYLE[f.tone]}`}>
                {f.text}
              </li>
            ))}
          </ul>
        </div>

        {audit && audit.rule && (
          <div className="rounded border bg-white p-3">
            <h2 className="text-sm font-semibold text-gray-800">
              Why the MSKCC GRCh38 canonical transcript won
            </h2>
            <p className="mt-1 text-sm text-gray-700">
              Rule applied: <span className="font-medium">{audit.rule}</span>
              {!shard.note && (
                <span className="ml-1 rounded bg-gray-100 px-1.5 py-0.5 text-[10px] text-gray-600">
                  derived, not curated
                </span>
              )}
            </p>
            <dl className="mt-2 grid grid-cols-2 gap-x-6 gap-y-1 text-xs text-gray-700 sm:grid-cols-3">
              <div><dt className="inline text-gray-500">Pick: </dt><dd className="inline font-mono">{audit.picked_enst || '—'}</dd></div>
              <div><dt className="inline text-gray-500">MANE Select: </dt><dd className="inline font-mono">{audit.mane_select_enst || 'none'}</dd></div>
              <div><dt className="inline text-gray-500">Annotated positions: </dt><dd className="inline">{audit.annotated_positions}</dd></div>
              <div><dt className="inline text-gray-500">Pick preserves/shifts/loses: </dt><dd className="inline">{audit.pick_positions_preserved}/{audit.pick_positions_shifted}/{audit.pick_positions_lost}</dd></div>
              <div><dt className="inline text-gray-500">MANE preserves/shifts/loses: </dt><dd className="inline">{audit.mane_positions_preserved}/{audit.mane_positions_shifted}/{audit.mane_positions_lost}</dd></div>
              <div><dt className="inline text-gray-500">Pick vs clinical diff: </dt><dd className="inline">{audit.pick_vs_clinical_diff || '—'}</dd></div>
            </dl>
          </div>
        )}

        <GeneBrowser shard={shard} transcripts={selected} highlight={highlight} />

        <details className="rounded border bg-white p-3">
          <summary className="cursor-pointer text-sm font-semibold text-gray-800">
            All transcripts referenced by any isoform list ({shard.transcripts.length})
          </summary>
          <table className="mt-2 w-full text-xs">
            <thead className="border-b text-left text-gray-600">
              <tr>
                <th className="py-1 pr-3">Transcript</th>
                <th className="py-1 pr-3">Assembly</th>
                <th className="py-1 pr-3">Lists</th>
                <th className="py-1 pr-3">Protein</th>
                <th className="py-1 pr-3">Exons</th>
                <th className="py-1 pr-3">GTEx mean</th>
                <th className="py-1 pr-3">Baitset</th>
              </tr>
            </thead>
            <tbody>
              {shard.transcripts.map(t => (
                <tr key={`${t.base}-${t.assembly}`} className="border-b last:border-0">
                  <td className="py-1 pr-3"><TxBadge t={t} /></td>
                  <td className="py-1 pr-3">{t.assembly}</td>
                  <td className="py-1 pr-3 text-gray-600">{t.lists.map(labelOf).join(', ')}</td>
                  <td className="py-1 pr-3">{t.protein_length ?? '—'}</td>
                  <td className="py-1 pr-3">{t.exon_count || '—'}</td>
                  <td className="py-1 pr-3">{t.gtex ? t.gtex.mean.toFixed(2) : '—'}</td>
                  <td className="py-1 pr-3">{t.baitset_fraction ? `${(parseFloat(t.baitset_fraction) * 100).toFixed(0)}%` : '—'}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </details>
      </div>
    </div>
  )
}
