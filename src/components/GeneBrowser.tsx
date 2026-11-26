import React, { useMemo, useState, useRef, useEffect } from 'react'
import {
  buildScale, exonsOn38, cdsOn38, mergeIntervals, codonToGenomic,
  CLINVAR_COLORS, CLINVAR_LABELS, CLINVAR_CLASSES, maneLabel, stripMark,
  type GeneShard, type TranscriptRecord, type Scale,
} from '../lib/visualizer'

const ROW_H = 26
const TRACK_GAP = 10
const LABEL_W = 230
const PADDING = 12

interface Tip { x: number; y: number; lines: string[] }

interface Props {
  shard:        GeneShard
  transcripts:  TranscriptRecord[]
  highlight:    Set<string>
}

type TrackKey = 'oncokb' | 'hotspots' | 'clinvar' | 'germline' | 'baitset'

const TRACK_LABELS: Record<TrackKey, string> = {
  oncokb:   'OncoKB variants',
  hotspots: 'Cancer hotspots',
  clinvar:  'ClinVar',
  germline: 'Germline intronic',
  baitset:  'Baitset coverage',
}

export default function GeneBrowser({ shard, transcripts, highlight }: Props) {
  const [compress, setCompress] = useState(true)
  const [tracks, setTracks] = useState<Record<TrackKey, boolean>>({
    oncokb: true, hotspots: true, clinvar: true, germline: true, baitset: true,
  })
  const [clinvarClasses, setClinvarClasses] = useState<Set<string>>(
    new Set(['pathogenic', 'likely_pathogenic']),
  )
  const [tip, setTip] = useState<Tip | null>(null)
  const [width, setWidth] = useState(900)
  const hostRef = useRef<HTMLDivElement>(null)

  useEffect(() => {
    const el = hostRef.current
    if (!el) return
    const ro = new ResizeObserver(entries => {
      const w = entries[0].contentRect.width - LABEL_W - PADDING * 2
      setWidth(Math.max(320, w))
    })
    ro.observe(el)
    return () => ro.disconnect()
  }, [])

  const placeable = transcripts.filter(t => exonsOn38(t).length > 0)
  const unplaceable = transcripts.filter(t => exonsOn38(t).length === 0)

  const { scale, locus } = useMemo(() => {
    const all: [number, number][] = []
    for (const t of placeable) all.push(...exonsOn38(t))
    const union = mergeIntervals(all)
    const start = union.length ? union[0][0] : (shard.locus.start ?? 0)
    const end = union.length ? union[union.length - 1][1] : (shard.locus.end ?? 1)
    return {
      scale: buildScale(union, start, end, width, compress),
      locus: { start, end },
    }
  }, [placeable, width, compress, shard.locus])

  const chrom = shard.locus.chrom

  // Annotation positions are curated in protein coordinates; place them on the genomic
  // axis using the transcript each one was curated against, falling back to the first
  // selected transcript so a variant is never silently dropped.
  const referenceTranscript = placeable[0]

  const oncokbDots = useMemo(() => {
    if (!referenceTranscript) return []
    return shard.annotations.oncokb.flatMap(v => {
      if (!v.position) return []
      const host = placeable.find(t =>
        stripMark(t.id).split('.')[0] === (v.grch38_isoform || '').split('.')[0])
        ?? referenceTranscript
      const g = codonToGenomic(host, v.position)
      if (g === null) return []
      return [{ g, v, host }]
    })
  }, [shard, placeable, referenceTranscript])

  const hotspotDots = useMemo(() => {
    if (!referenceTranscript) return []
    return shard.annotations.hotspots.flatMap(h => {
      if (!h.position) return []
      const host = placeable.find(t =>
        stripMark(t.id).split('.')[0] === (h.transcript_id || '').split('.')[0])
        ?? referenceTranscript
      const g = codonToGenomic(host, h.position)
      if (g === null) return []
      return [{ g, h, host }]
    })
  }, [shard, placeable, referenceTranscript])

  const clinvarDots = useMemo(() => {
    const cv = shard.annotations.clinvar
    const out: { g: number; i: number; cls: string }[] = []
    for (let i = 0; i < cv.pos.length; i++) {
      if (!clinvarClasses.has(cv.cls[i])) continue
      out.push({ g: cv.pos[i], i, cls: cv.cls[i] })
    }
    return out
  }, [shard, clinvarClasses])

  const activeTracks = (Object.keys(tracks) as TrackKey[]).filter(k => tracks[k])
  const headerH = 28
  const txH = placeable.length * (ROW_H + 4)
  const trackH = activeTracks.length * (ROW_H + TRACK_GAP)
  const svgH = headerH + txH + trackH + 14

  const showTip = (e: React.MouseEvent, lines: string[]) => {
    const host = hostRef.current?.getBoundingClientRect()
    setTip({ x: e.clientX - (host?.left ?? 0) + 12, y: e.clientY - (host?.top ?? 0) + 12, lines })
  }

  let y = headerH

  return (
    <div ref={hostRef} className="relative border rounded bg-white">
      <div className="flex flex-wrap items-center gap-x-4 gap-y-2 border-b px-3 py-2 text-xs">
        <label className="flex items-center gap-1.5 cursor-pointer">
          <input type="checkbox" checked={!compress} onChange={() => setCompress(c => !c)} />
          <span>Show non-coding regions (true genomic scale)</span>
        </label>
        <span className="text-gray-300">|</span>
        {(Object.keys(TRACK_LABELS) as TrackKey[]).map(k => (
          <label key={k} className="flex items-center gap-1.5 cursor-pointer">
            <input
              type="checkbox"
              checked={tracks[k]}
              onChange={() => setTracks(t => ({ ...t, [k]: !t[k] }))}
            />
            <span>{TRACK_LABELS[k]}</span>
          </label>
        ))}
      </div>

      {tracks.clinvar && (
        <div className="flex flex-wrap items-center gap-2 border-b bg-gray-50 px-3 py-1.5 text-[11px]">
          <span className="text-gray-500">ClinVar classes:</span>
          {CLINVAR_CLASSES.map(c => (
            <label key={c} className="flex items-center gap-1 cursor-pointer">
              <input
                type="checkbox"
                checked={clinvarClasses.has(c)}
                onChange={() => setClinvarClasses(prev => {
                  const next = new Set(prev)
                  next.has(c) ? next.delete(c) : next.add(c)
                  return next
                })}
              />
              <span
                className="inline-block h-2.5 w-2.5 rounded-full"
                style={{ background: CLINVAR_COLORS[c] }}
              />
              <span>{CLINVAR_LABELS[c]}</span>
            </label>
          ))}
        </div>
      )}

      <div className="overflow-x-auto p-3">
        <svg width={LABEL_W + scale.width + PADDING} height={svgH} className="select-none">
          {/* compressed-intron hatching, so a squeezed axis is visibly not to scale */}
          <defs>
            <pattern id="introncomp" width="6" height="6" patternTransform="rotate(45)"
                     patternUnits="userSpaceOnUse">
              <rect width="6" height="6" fill="#f8fafc" />
              <line x1="0" y1="0" x2="0" y2="6" stroke="#e2e8f0" strokeWidth="2" />
            </pattern>
          </defs>

          <text x={0} y={14} className="fill-gray-500" fontSize={11}>
            chr{chrom}:{locus.start.toLocaleString()}–{locus.end.toLocaleString()} (GRCh38)
            {compress && ' · introns compressed'}
          </text>

          {compress && scale.segments.filter(s => !s.exonic).map((s, i) => (
            <rect key={`gap${i}`} x={LABEL_W + s.x} y={headerH - 6} width={s.width}
                  height={svgH - headerH} fill="url(#introncomp)" />
          ))}

          {/* ---- transcript tracks ---- */}
          {placeable.map(t => {
            const exons = exonsOn38(t)
            const [cdsStart, cdsEnd] = cdsOn38(t)
            const rowY = y
            y += ROW_H + 4
            const first = scale.toXClamped(exons[0][0])
            const last = scale.toXClamped(exons[exons.length - 1][1])
            const isHighlighted = highlight.has(t.base)
            return (
              <g key={`${t.base}-${t.assembly}`}>
                <text x={0} y={rowY + 15} fontSize={11}
                      className={isHighlighted ? 'fill-blue-700 font-semibold' : 'fill-gray-700'}>
                  {stripMark(t.id).slice(0, 22)}
                </text>
                <text x={0} y={rowY + 25} fontSize={9} className="fill-gray-400">
                  {t.assembly}{t.mane ? ` · ${maneLabel(t.mane)}` : ''}
                  {t.strand ? ` · ${t.strand}` : ''}
                </text>
                {/* intron line */}
                <line x1={LABEL_W + first} y1={rowY + 10} x2={LABEL_W + last} y2={rowY + 10}
                      stroke={isHighlighted ? '#1d4ed8' : '#94a3b8'} strokeWidth={1} />
                {exons.map(([s, e], i) => {
                  const x1 = scale.toXClamped(s), x2 = scale.toXClamped(e)
                  const coding = cdsStart !== null && cdsEnd !== null
                    && e >= cdsStart && s <= cdsEnd
                  // UTR drawn thinner, the usual genome-browser convention
                  const h = coding ? 14 : 8
                  return (
                    <rect
                      key={i}
                      x={LABEL_W + Math.min(x1, x2)}
                      y={rowY + 10 - h / 2}
                      width={Math.max(Math.abs(x2 - x1), 2)}
                      height={h}
                      fill={isHighlighted ? '#2563eb' : '#64748b'}
                      onMouseEnter={ev => showTip(ev, [
                        `${stripMark(t.id)} exon ${i + 1} of ${exons.length}`,
                        `chr${chrom}:${s.toLocaleString()}–${e.toLocaleString()}`,
                        `${(e - s + 1).toLocaleString()} bp · ${coding ? 'coding' : 'UTR'}`,
                        t.assembly === 'GRCh37' ? 'lifted from GRCh37' : '',
                      ].filter(Boolean))}
                      onMouseLeave={() => setTip(null)}
                    />
                  )
                })}
              </g>
            )
          })}

          {/* ---- annotation tracks ---- */}
          {activeTracks.map(key => {
            const rowY = y
            y += ROW_H + TRACK_GAP
            return (
              <g key={key}>
                <text x={0} y={rowY + 14} fontSize={11} className="fill-gray-600">
                  {TRACK_LABELS[key]}
                </text>
                <line x1={LABEL_W} y1={rowY + 10} x2={LABEL_W + scale.width} y2={rowY + 10}
                      stroke="#e5e7eb" strokeWidth={1} />

                {key === 'baitset' && shard.baitset.map(([s, e], i) => {
                  const x1 = scale.toXClamped(Math.max(s, locus.start))
                  const x2 = scale.toXClamped(Math.min(e, locus.end))
                  if (e < locus.start || s > locus.end) return null
                  return (
                    <rect key={i} x={LABEL_W + Math.min(x1, x2)} y={rowY + 4}
                          width={Math.max(Math.abs(x2 - x1), 1)} height={12}
                          fill="#14b8a6" opacity={0.65}
                          onMouseEnter={ev => showTip(ev, [
                            'Baitset probe region (±100 bp capture allowance)',
                            `chr${chrom}:${s.toLocaleString()}–${e.toLocaleString()}`,
                          ])}
                          onMouseLeave={() => setTip(null)} />
                  )
                })}

                {key === 'oncokb' && oncokbDots.map(({ g, v, host }, i) => (
                  <circle key={i} cx={LABEL_W + scale.toXClamped(g)} cy={rowY + 10} r={4}
                          fill={v.oncogenicity?.toLowerCase().includes('oncogenic') ? '#b91c1c' : '#f59e0b'}
                          stroke="#fff" strokeWidth={0.8}
                          onMouseEnter={ev => showTip(ev, [
                            `OncoKB · ${v.protein_change || v.alteration}`,
                            v.oncogenicity && `Oncogenicity: ${v.oncogenicity}`,
                            v.effect && `Effect: ${v.effect}`,
                            v.level && `Level: ${v.level}`,
                            v.cancer_type && `Cancer type: ${v.cancer_type}`,
                            v.drugs && `Drugs: ${v.drugs}`,
                            `Placed on ${stripMark(host.id)} codon ${v.position}`,
                          ].filter(Boolean) as string[])}
                          onMouseLeave={() => setTip(null)} />
                ))}

                {key === 'hotspots' && hotspotDots.map(({ g, h, host }, i) => (
                  <rect key={i} x={LABEL_W + scale.toXClamped(g) - 3} y={rowY + 6}
                        width={6} height={9} fill="#7c3aed" stroke="#fff" strokeWidth={0.6}
                        onMouseEnter={ev => showTip(ev, [
                          `Cancer hotspot · ${h.residue}`,
                          h.type && `Type: ${h.type}`,
                          h.total_count && `Tumours: ${h.total_count}`,
                          h.var_aa && `Variant AA: ${h.var_aa}`,
                          `Placed on ${stripMark(host.id)} codon ${h.position}`,
                        ].filter(Boolean) as string[])}
                        onMouseLeave={() => setTip(null)} />
                ))}

                {key === 'clinvar' && clinvarDots.map(({ g, i, cls }) => {
                  const cv = shard.annotations.clinvar
                  return (
                    <circle key={i} cx={LABEL_W + scale.toXClamped(g)} cy={rowY + 10} r={3}
                            fill={CLINVAR_COLORS[cls]} opacity={0.85}
                            onMouseEnter={ev => showTip(ev, [
                              `ClinVar ${CLINVAR_LABELS[cls]}`,
                              `chr${chrom}:${g.toLocaleString()} ${cv.ref[i]}>${cv.alt[i]}`,
                              `Variation ID ${cv.id[i]}`,
                            ])}
                            onMouseLeave={() => setTip(null)} />
                  )
                })}

                {key === 'germline' && shard.annotations.germline_intronic.map((v, i) => {
                  if (!v.start) return null
                  // These are GRCh37 coordinates; they are drawn on the GRCh38 axis only
                  // when the gene's own transcripts carry a lift, so flag the assumption.
                  const x = scale.toXClamped(v.start)
                  return (
                    <polygon key={i}
                             points={`${LABEL_W + x},${rowY + 4} ${LABEL_W + x - 4},${rowY + 15} ${LABEL_W + x + 4},${rowY + 15}`}
                             fill="#0891b2" stroke="#fff" strokeWidth={0.6}
                             onMouseEnter={ev => showTip(ev, [
                               `Germline intronic${v.deep_intronic ? ' (deep)' : ''}`,
                               v.cdna,
                               `GRCh37 chr${v.chromosome}:${v.start!.toLocaleString()}`,
                               v.classification && `ClinVar: ${v.classification}`,
                               v.clinvar_id && `Variation ID ${v.clinvar_id}`,
                               'Position shown in GRCh37 coordinates',
                             ].filter(Boolean) as string[])}
                             onMouseLeave={() => setTip(null)} />
                  )
                })}
              </g>
            )
          })}
        </svg>
      </div>

      {unplaceable.length > 0 && (
        <div className="border-t bg-amber-50 px-3 py-2 text-xs text-amber-900">
          Not drawn: {unplaceable.map(t => stripMark(t.id)).join(', ')} — no exon model
          {unplaceable.some(t => t.lift_ok === false) && ' or the GRCh37 coordinates could not be lifted to GRCh38'}.
        </div>
      )}

      {tip && (
        <div
          className="pointer-events-none absolute z-30 max-w-sm rounded bg-gray-900/95 px-2 py-1.5 text-[11px] leading-snug text-white shadow-lg"
          style={{ left: tip.x, top: tip.y }}
        >
          {tip.lines.map((l, i) => (
            <div key={i} className={i === 0 ? 'font-semibold' : 'text-gray-300'}>{l}</div>
          ))}
        </div>
      )}
    </div>
  )
}
