import React, { useMemo, useState, useRef, useEffect } from 'react'
import {
  buildScale, exonsOn38, cdsOn38, mergeIntervals, codonToGenomic,
  CLINVAR_COLORS, CLINVAR_LABELS, CLINVAR_CLASSES, maneLabel, stripMark, baseId,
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
  /** +1 when the page counts the stop codon as a residue. */
  aaOffset?:    number
}

type TrackKey = 'oncokb' | 'hotspots' | 'clinvar' | 'germline' | 'baitset'

const TRACK_LABELS: Record<TrackKey, string> = {
  oncokb:   'OncoKB variants',
  hotspots: 'Cancer hotspots',
  clinvar:  'ClinVar',
  germline: 'Germline intronic',
  baitset:  'Baitset coverage',
}

export default function GeneBrowser({ shard, transcripts, highlight, aaOffset = 0 }: Props) {
  const [compress, setCompress] = useState(true)
  const [tracks, setTracks] = useState<Record<TrackKey, boolean>>({
    oncokb: true, hotspots: true, clinvar: true, germline: true, baitset: true,
  })
  const [clinvarClasses, setClinvarClasses] = useState<Set<string>>(
    new Set(['pathogenic', 'likely_pathogenic']),
  )
  const [tip, setTip] = useState<Tip | null>(null)
  const [width, setWidth] = useState(900)
  // Zoom multiplies the drawing width and the host scrolls; the coordinate transform is
  // rebuilt at the new width so exon boundaries stay exact rather than being scaled.
  const [zoom, setZoom] = useState(1)
  const [drag, setDrag] = useState<{ x0: number; x1: number } | null>(null)
  const scrollRef = useRef<HTMLDivElement>(null)
  // Where the view should settle after a zoom, as a fraction of the drawing width. Applied
  // once the SVG has been laid out at the new width, so the dragged region ends up centred
  // instead of the scroll position staying where it was.
  const pendingCentre = useRef<number | null>(null)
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
      scale: buildScale(union, start, end, width * zoom, compress),
      locus: { start, end },
    }
  }, [placeable, width, zoom, compress, shard.locus])

  const chrom = shard.locus.chrom

  // Annotation positions are curated in protein coordinates; place them on the genomic
  // axis using the transcript each one was curated against, falling back to the first
  // selected transcript so a variant is never silently dropped.
  const referenceTranscript = placeable[0]

  const oncokbDots = useMemo(() => {
    if (!referenceTranscript) return []
    return shard.annotations.oncokb.flatMap(v => {
      if (!v.position) return []
      // OncoKB and cancer hotspots publish transcript ids without a version, so this one
      // match is necessarily on the accession. Everything that compares sequences uses the
      // full versioned id.
      const host = placeable.find(t =>
        baseId(t.id) === baseId(v.grch38_isoform || '')) ?? referenceTranscript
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
        baseId(t.id) === baseId(h.transcript_id || '')) ?? referenceTranscript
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

  useEffect(() => {
    const host = scrollRef.current
    if (!host || pendingCentre.current === null) return
    const target = pendingCentre.current * scale.width
    host.scrollLeft = Math.max(0, target - host.clientWidth / 2)
    pendingCentre.current = null
  }, [scale.width])

  // Row geometry is computed once and shared by the label column and the plot, so the two
  // SVGs stay aligned no matter how many tracks are enabled.
  const labelRows: { key: string; y: number; primary: string; secondary: string; bold: boolean }[] = []
  {
    let ly = headerH
    for (const t of placeable) {
      labelRows.push({
        key: `${t.base}-${t.assembly}`,
        y: ly,
        primary: stripMark(t.id).slice(0, 24),
        secondary: `${t.assembly}${t.mane ? ` · ${maneLabel(t.mane)}` : ''}`
          + `${t.strand ? ` · ${t.strand}` : ''}`
          + `${t.protein_length ? ` · ${t.protein_length + aaOffset} aa` : ''}`,
        bold: highlight.has(t.base),
      })
      ly += ROW_H + 4
    }
    for (const key of activeTracks) {
      labelRows.push({ key, y: ly, primary: TRACK_LABELS[key], secondary: '', bold: false })
      ly += ROW_H + TRACK_GAP
    }
  }

  let y = headerH

  return (
    <div ref={hostRef} className="relative border rounded bg-white">
      <div className="flex flex-wrap items-center gap-x-4 gap-y-2 border-b px-3 py-2 text-xs">
        <label className="flex items-center gap-1.5 cursor-pointer">
          <input type="checkbox" checked={!compress} onChange={() => setCompress(c => !c)} />
          <span>Show non-coding regions</span>
        </label>
        <span className="text-gray-300">|</span>
        <span className="flex items-center gap-1">
          <span className="text-gray-500">Zoom</span>
          <button onClick={() => setZoom(z => Math.max(1, +(z / 1.5).toFixed(3)))}
                  disabled={zoom <= 1}
                  className="rounded border px-1.5 leading-5 disabled:opacity-40 hover:bg-gray-50"
                  title="Zoom out">−</button>
          <span className="w-10 text-center tabular-nums">{zoom.toFixed(1)}×</span>
          <button onClick={() => setZoom(z => Math.min(40, +(z * 1.5).toFixed(3)))}
                  className="rounded border px-1.5 leading-5 hover:bg-gray-50"
                  title="Zoom in">+</button>
          <button onClick={() => { pendingCentre.current = null; setZoom(1) }}
                  disabled={zoom === 1}
                  className="rounded border px-1.5 leading-5 disabled:opacity-40 hover:bg-gray-50"
                  title="Reset zoom">reset</button>
        </span>
        <span className="text-gray-400">drag across the plot to zoom to a region</span>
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

      <div className="flex p-3">
        {/* Fixed label column: stays put while the plot scrolls horizontally. */}
        <svg width={LABEL_W} height={svgH} className="shrink-0 select-none bg-white">
          {labelRows.map(row => (
            <g key={row.key}>
              <text x={0} y={row.y + 15} fontSize={11}
                    className={row.bold ? 'fill-blue-700 font-semibold' : 'fill-gray-700'}>
                {row.primary}
              </text>
              {row.secondary && (
                <text x={0} y={row.y + 25} fontSize={9} className="fill-gray-400">
                  {row.secondary}
                </text>
              )}
            </g>
          ))}
        </svg>

        <div ref={scrollRef} className="flex-1 overflow-x-auto">
        <svg
          width={scale.width + PADDING}
          height={svgH}
          className={`select-none ${drag ? 'cursor-col-resize' : 'cursor-crosshair'}`}
          onMouseDown={e => {
            const box = (e.currentTarget as SVGSVGElement).getBoundingClientRect()
            const x = e.clientX - box.left
            if (x >= 0) setDrag({ x0: x, x1: x })
          }}
          onMouseMove={e => {
            if (!drag) return
            const box = (e.currentTarget as SVGSVGElement).getBoundingClientRect()
            setDrag({ ...drag, x1: e.clientX - box.left })
          }}
          onMouseUp={() => {
            if (!drag) return
            const span = Math.abs(drag.x1 - drag.x0)
            const midpoint = (drag.x0 + drag.x1) / 2
            // Remember the midpoint as a fraction of the current drawing, so it can be
            // re-centred once the new, wider layout exists.
            pendingCentre.current = Math.min(1, Math.max(0, midpoint / scale.width))
            // A click rather than a drag: step in one notch instead of selecting nothing.
            if (span < 8) setZoom(z => Math.min(40, +(z * 1.5).toFixed(3)))
            else setZoom(z => Math.min(40, +(z * (scale.width / span)).toFixed(3)))
            setDrag(null)
          }}
          onMouseLeave={() => setDrag(null)}
        >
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

          {drag && Math.abs(drag.x1 - drag.x0) >= 8 && (
            <rect
              x={Math.min(drag.x0, drag.x1)}
              y={headerH - 6}
              width={Math.abs(drag.x1 - drag.x0)}
              height={svgH - headerH}
              fill="#3b82f6" opacity={0.15} stroke="#3b82f6" strokeWidth={1}
            />
          )}

          {compress && scale.segments.filter(s => !s.exonic).map((s, i) => (
            <rect key={`gap${i}`} x={s.x} y={headerH - 6} width={s.width}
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
                {/* intron line */}
                <line x1={first} y1={rowY + 10} x2={last} y2={rowY + 10}
                      stroke={isHighlighted ? '#1d4ed8' : '#94a3b8'} strokeWidth={1} />
                {exons.map(([s, e], i) => {
                  // Each exon is split AT the CDS boundaries, not classified as a whole.
                  // Deciding one height per exon drew AR's exon 8 -- 156 bp of CDS
                  // followed by 6,778 bp of 3' UTR -- as entirely coding, and every
                  // coding transcript in the set has at least one such mixed exon.
                  const segs: { s: number; e: number; coding: boolean }[] = []
                  if (cdsStart === null || cdsEnd === null) {
                    segs.push({ s, e, coding: false })
                  } else {
                    if (s < cdsStart) segs.push({ s, e: Math.min(e, cdsStart - 1), coding: false })
                    const ls = Math.max(s, cdsStart), le = Math.min(e, cdsEnd)
                    if (ls <= le) segs.push({ s: ls, e: le, coding: true })
                    if (e > cdsEnd) segs.push({ s: Math.max(s, cdsEnd + 1), e, coding: false })
                  }
                  const bp = (x: { s: number; e: number }) => x.e - x.s + 1
                  const codingBp = segs.filter(x => x.coding).reduce((n, x) => n + bp(x), 0)
                  // Which UTR a flank is depends on the strand: the low-coordinate end is
                  // 5' on the plus strand and 3' on the minus.
                  const flank = (x: { s: number; e: number }) =>
                    (x.s < (cdsStart ?? 0)) === (t.strand !== '-') ? "5′ UTR" : "3′ UTR"
                  const parts = segs.map(x =>
                    `${bp(x).toLocaleString()} bp ${x.coding ? 'coding' : flank(x)}`)
                  return (
                    <g
                      key={i}
                      onMouseEnter={ev => showTip(ev, [
                        // Numbered in TRANSCRIPT order, so exon 1 is the 5' exon.
                        // exonsOn38 returns them by coordinate, which runs backwards
                        // on the minus strand -- BRAF's exon 1 was being called 18,
                        // the reverse of the clinical interval_list and of RefSeq.
                        `${stripMark(t.id)} exon `
                          + `${t.strand === '-' ? exons.length - i : i + 1}`
                          + ` of ${exons.length}`,
                        `chr${chrom}:${s.toLocaleString()}–${e.toLocaleString()}`,
                        `${(e - s + 1).toLocaleString()} bp · ${parts.join(' + ')}`,
                        t.assembly === 'GRCh37' ? 'lifted from GRCh37' : '',
                      ].filter(Boolean))}
                      onMouseLeave={() => setTip(null)}
                    >
                      {segs.map((seg, j) => {
                        const x1 = scale.toXClamped(seg.s), x2 = scale.toXClamped(seg.e)
                        const h = seg.coding ? 14 : 8
                        return (
                          <rect
                            key={j}
                            x={Math.min(x1, x2)}
                            y={rowY + 10 - h / 2}
                            width={Math.max(Math.abs(x2 - x1), seg.coding && codingBp ? 2 : 1)}
                            height={h}
                            fill={isHighlighted ? '#2563eb' : '#64748b'}
                          />
                        )
                      })}
                    </g>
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
                <line x1={0} y1={rowY + 10} x2={scale.width} y2={rowY + 10}
                      stroke="#e5e7eb" strokeWidth={1} />

                {key === 'baitset' && shard.baitset.map(([s, e], i) => {
                  const x1 = scale.toXClamped(Math.max(s, locus.start))
                  const x2 = scale.toXClamped(Math.min(e, locus.end))
                  if (e < locus.start || s > locus.end) return null
                  return (
                    <rect key={i} x={Math.min(x1, x2)} y={rowY + 4}
                          width={Math.max(Math.abs(x2 - x1), 1)} height={12}
                          fill="#14b8a6" opacity={0.65}
                          onMouseEnter={ev => showTip(ev, [
                            'Baitset probe region (as recorded, overlaps merged)',
                            `chr${chrom}:${s.toLocaleString()}–${e.toLocaleString()}`,
                          ])}
                          onMouseLeave={() => setTip(null)} />
                  )
                })}

                {key === 'oncokb' && oncokbDots.map(({ g, v, host }, i) => (
                  <circle key={i} cx={scale.toXClamped(g)} cy={rowY + 10} r={4}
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
                  <rect key={i} x={scale.toXClamped(g) - 3} y={rowY + 6}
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
                    <circle key={i} cx={scale.toXClamped(g)} cy={rowY + 10} r={3}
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
                             points={`${x},${rowY + 4} ${x - 4},${rowY + 15} ${x + 4},${rowY + 15}`}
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
