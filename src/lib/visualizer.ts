// Types and coordinate helpers for the transcript visualiser.
//
// Everything is drawn on a GRCh38 genomic axis. GRCh37 transcripts carry their exon
// boundaries pre-lifted by the build (lifted_exon_starts / lifted_exon_ends); a transcript
// whose boundaries did not lift is marked lift_ok === false and is shown as unplaceable
// rather than drawn at the wrong coordinates.

export type Assembly = 'GRCh37' | 'GRCh38'
export type IdType = 'ensembl' | 'refseq'
export type ManeStatus = 'mane_select' | 'mane_plus_clinical' | null

export interface ListDef {
  key:      string
  label:    string
  assembly: Assembly
}

export interface GtexEntry {
  mean:       number
  median:     number
  max:        number
  max_tissue: string
  dataset:    string
  /** 1 = highest mean expression among ALL transcripts GTEx reports for this gene */
  rank?:                       number
  gene_transcripts_in_gtex?:   number
  gene_top_mean?:              number | null
}

export interface PositionOutcome {
  preserved: number
  shifted:   number
  lost:      number
  total:     number
}

export interface TranscriptRecord {
  base:            string
  id:              string
  assembly:        Assembly
  type:            IdType
  lists:           string[]
  mane:            ManeStatus
  /** Set when the accession is MANE but at a different version than this record. */
  mane_other_version?: ManeStatus
  chrom:           string
  strand:          '+' | '-' | ''
  tx_start:        number | null
  tx_end:          number | null
  cds_start:       number | null
  cds_end:         number | null
  exon_starts:     number[]
  exon_ends:       number[]
  exon_count:      number
  utr5_length:     string
  utr3_length:     string
  cds_length:      string
  codon_count:     string
  protein_length:  number | null
  biotype:         string
  gtex:            GtexEntry | null
  /** Context for a transcript GTEx has no entry for, so the gap can explain itself. */
  gtex_absent?: {
    gene_transcripts_in_gtex: number
    gene_top_mean:            number
    reason:                   string
    nearest:                  { base: string; aa: number; aa_delta: number
                                mean: number; rank?: number } | null
  }
  baitset_fraction: string
  baitset_exons_uncovered: string
  clinvar_path_lp_coding: string
  modelled:        boolean
  /** set when the drawn exon structure comes from a different version of the accession */
  model_from_version?: string | null
  /** Which annotation release the exon model was read from. Releases only carry the
   *  versions current when they were cut, so a clinical list naming an older version is
   *  modelled from an older release -- worth showing, since it is why two transcripts
   *  with the same protein can still differ in their drawn structure. */
  model_release?: string | null
  protein:         string
  oncokb_positions?:   PositionOutcome
  hotspots_positions?: PositionOutcome
  lifted_exon_starts?: number[]
  lifted_exon_ends?:   number[]
  lifted_tx_start?:    number
  lifted_tx_end?:      number
  lifted_cds_start?:   number | null
  lifted_cds_end?:     number | null
  lift_ok?:            boolean
}

export interface OncoKbVariant {
  /** versioned transcript id -> codon this variant sits at on that transcript */
  placed?:        Record<string, number | null>
  /** other names OncoKB gives the same variant, e.g. its numbering in the other frame */
  aliases?:       string[]
  alteration:     string
  protein_change: string
  position:       number | null
  setting:        string
  oncogenicity:   string
  effect:         string
  level:          string
  cancer_type:    string
  drugs:          string
  grch37_isoform: string
  grch38_isoform: string
}

export interface HotspotVariant {
  assembly?:      Assembly
  placed?:        Record<string, number | null>
  residue:       string
  position:      number | null
  ref_aa:        string
  var_aa:        string
  type:          string
  class:         string
  total_count:   string
  transcript_id: string
}

export interface GermlineVariant {
  chromosome:     string
  start:          number | null
  end:            number | null
  ref:            string
  alt:            string
  cdna:           string
  clinvar_id:     string
  classification: string
  comments:       string
  deep_intronic:  boolean
}

export interface ClinvarColumns {
  pos: number[]
  end: number[]
  ref: string[]
  alt: string[]
  id:  string[]
  cls: string[]
}

export interface Warning {
  level:        'high' | 'medium' | 'low'
  code:         string
  text:         string
  detail_kind?: string
  /** Set when the warning concerns one specific transcript, so it can be scoped to the
   *  pair a user has actually selected rather than every transcript the gene touches. */
  transcript?:  string
}

export interface AnnotationChange {
  code:  'oncokb_shift' | 'oncokb_loss' | 'hotspot_shift' | 'hotspot_loss'
       | 'clinvar_loss' | 'clinvar_gain'
  label: string
  text:  string
  /** Omitted for the OncoKB and hotspot tags: the tag says whether A or B needs new
   *  numbers, and a single count cannot describe two transcripts at once. */
  count?: number
}

/**
 * What a reader should look at for this pair of transcripts.
 *
 * Each transcript carries [preserved, shifted, lost] measured against the GRCh37 curated
 * location, so the OncoKB and hotspot tags ask of EACH side "does this transcript need
 * new position numbers?" rather than comparing A against B. A tag therefore carries no
 * single count -- it names which side or sides are affected.
 */
export function annotationChanges(
  a: { ok: number[]; hs: number[]; cv: number } | undefined,
  b: { ok: number[]; hs: number[]; cv: number } | undefined,
): AnnotationChange[] {
  if (!a || !b) return []
  const out: AnnotationChange[] = []

  // OncoKB and hotspot tags flag EITHER transcript whose annotations differ from the
  // GRCh37 curated location. Not a single A -> B count: each transcript has its own
  // answer against that baseline, and the two can differ.
  //
  // [preserved, shifted, lost, allele]. "allele" keeps the codon number but carries a
  // different residue there -- HLA-A's hotspot L180 is R180 on NM_001242758.1, the same
  // protein read from a different reference allele. It still changes when you switch
  // transcript, so it is tagged alongside a shift rather than passed over.
  const sides = (onA: number, onB: number) =>
    onA && onB ? 'A and B' : onA ? 'A' : 'B'
  const flag = (
    code: AnnotationChange['code'], label: string,
    onA: number, onB: number, text: (where: string) => string,
  ) => {
    if (!onA && !onB) return
    out.push({ code, label, text: text(sides(onA, onB)) })
  }
  const pair = (
    key: 'ok' | 'hs', shiftCode: AnnotationChange['code'],
    lossCode: AnnotationChange['code'], shiftLabel: string, lossLabel: string,
    noun: string,
  ) => {
    const [, aS = 0, aL = 0, aA = 0] = a[key], [, bS = 0, bL = 0, bA = 0] = b[key]
    flag(shiftCode, shiftLabel, aS + aA, bS + bA, where => {
      const parts: string[] = []
      if (aS || bS) parts.push('need a different position number from the GRCh37 location')
      if (aA || bA) parts.push('sit at the same codon but carry a different reference residue')
      return `${noun} ${parts.join(', and others ')} on ${where}`
    })
    flag(lossCode, lossLabel, aL, bL, where => `${noun} have no position at all on ${where}`)
  }
  pair('ok', 'oncokb_shift', 'oncokb_loss', 'OncoKB shift', 'OncoKB lost', 'OncoKB variants')
  pair('hs', 'hotspot_shift', 'hotspot_loss', 'Hotspot shift', 'Hotspot lost', 'Cancer hotspots')

  // ClinVar is a count of variants inside each transcript's exons, so a delta between A
  // and B is the whole story and the number is worth showing.
  const add = (
    code: AnnotationChange['code'], label: string, count: number, text: string,
  ) => { if (count > 0) out.push({ code, label, text, count }) }
  add('clinvar_loss', 'ClinVar loss', Math.max(0, a.cv - b.cv),
      `${Math.max(0, a.cv - b.cv)} fewer pathogenic/likely pathogenic ClinVar variant(s) fall in B's coding exons (${a.cv} → ${b.cv})`)
  add('clinvar_gain', 'ClinVar gain', Math.max(0, b.cv - a.cv),
      `${Math.max(0, b.cv - a.cv)} more pathogenic/likely pathogenic ClinVar variant(s) fall in B's coding exons (${a.cv} → ${b.cv})`)
  return out
}

/**
 * Warnings about the SOURCE annotation rather than about the comparison.
 *
 * These describe OncoKB's own data — a variant at a position no transcript carries, or
 * numbering that does not follow the transcript OncoKB declares. They are true regardless
 * of which two lists are selected, so they do not belong on a per-row "what to look at"
 * tag: they fired even when both lists chose the same transcript. Shown on the gene page
 * under their own heading instead.
 */
export const SOURCE_ANNOTATION_CODES = new Set([
  'oncokb_unlocatable', 'oncokb_frame_disagreement',
])

/** Warnings relevant to the selected pair: gene-level ones, plus those naming A or B. */
export function warningsFor(
  all: Warning[], ids: (string | undefined)[], includeSourceNotes = true,
): Warning[] {
  const selected = new Set(ids.filter(Boolean).map(id => stripMark(id as string)))
  return all.filter(w =>
    (includeSourceNotes || !SOURCE_ANNOTATION_CODES.has(w.code))
    && (!w.transcript || selected.has(stripMark(w.transcript))))
}

export interface OncoKbShift {
  change:       string
  from:         string
  to:           string
  outcome:      string
  oncogenicity: string
  level:        string
  explanation:  string
}

export interface GeneShard {
  gene:            string
  hgnc_id:         string
  ensembl_gene_id: string
  role:            string
  note:            string
  locus:           { chrom: string; start: number | null; end: number | null }
  transcripts:     TranscriptRecord[]
  pairs:           Record<string, number>
  annotations: {
    oncokb:            OncoKbVariant[]
    hotspots:          HotspotVariant[]
    clinvar:           ClinvarColumns
    germline_intronic: GermlineVariant[]
  }
  baitset:       [number, number][]
  warnings:      Warning[]
  oncokb_shifts: OncoKbShift[]
  audit:    Record<string, string> | null
}

export interface IndexGene {
  gene:            string
  hgnc_id:         string
  ensembl_gene_id: string
  entrez_gene_id:  string
  role:            string
  note:            string
  picks:           Record<string, { ensembl: string; refseq: string }>
  counts:          { oncokb: number; hotspots: number; clinvar_path_lp: number; germline_intronic: number }
  warnings:        Warning[]
  /** versioned transcript id -> MANE status, for tagging picks in the table */
  mane:            Record<string, ManeStatus>
  /** versioned transcript id -> annotation outcome, for table-level filtering.
   *  ok / hs are [preserved, shifted, lost]; cv is pathogenic+LP ClinVar in coding exons. */
  tx:              Record<string, { ok: number[]; hs: number[]; cv: number }>
  /** transcript id -> codon of each hotspot on that transcript (0 = not present) */
  /** transcript id -> codon of each OncoKB variant on that transcript (0 = not present) */
  pairs:           Record<string, number>
}

export interface VisualizerIndex {
  meta: {
    ensembl_version:        number
    ensembl_grch37_version: number
    mane_version:           string
    gtex_dataset:           string
    refseq_grch37:          string
    refseq_grch38:          string
    gene_count:             number
    lists:                  ListDef[]
  }
  genes: IndexGene[]
}

// ---------------------------------------------------------------------------
// transcript id helpers
// ---------------------------------------------------------------------------

/** Auto-completed versions are flagged in the data; keep the mark out of lookups. */
export function stripMark(id: string): string {
  return (id || '').replace(/[*!]+$/, '')
}

/**
 * The accession without its version.
 *
 * Only safe for grouping and for sources that publish bare ids (cancer hotspots name
 * transcripts without a version). It must never decide whether two transcripts are the
 * same: NM_002468.4 is 309 aa and NM_002468.5 is 296 aa. Use sameTranscript() for that.
 */
export function baseId(id: string): string {
  return stripMark(id).split('.')[0]
}

/** Identity comparison. Two ids are the same transcript only at the same version. */
export function sameTranscript(a: string, b: string): boolean {
  return !!a && !!b && stripMark(a) === stripMark(b)
}

/** '*' = version completed, '!' = version guessed from the reference. */
export function versionMark(id: string): '' | '*' | '!' {
  const m = (id || '').match(/([*!])$/)
  return (m ? m[1] : '') as '' | '*' | '!'
}

/** The transcript a list picks for a gene, preferring Ensembl when both exist. */
export function pickFor(gene: IndexGene, listKey: string): string {
  const pick = gene.picks?.[listKey]
  if (!pick) return ''
  return pick.ensembl || pick.refseq || ''
}

/**
 * Pair keys carry the version on both sides.
 *
 * Dropping it collides across assemblies: MYD88 has NM_002468.4 (309 aa, GRCh37) and
 * NM_002468.5 (296 aa, GRCh38), which are 13 residues apart. Keyed by accession alone one
 * pair overwrites the other and the difference disappears.
 */
export function pairKey(a: string, b: string): string {
  const [x, y] = [stripMark(a), stripMark(b)].sort()
  return `${x}|${y}`
}

/** Protein differences between two picks, or null when either is missing/unaligned. */
export function pairDiff(gene: IndexGene, aId: string, bId: string): number | null {
  if (!aId || !bId) return null
  const a = stripMark(aId), b = stripMark(bId)
  if (a === b) return 0
  const value = gene.pairs?.[pairKey(a, b)]
  return value === undefined ? null : value
}

// ---------------------------------------------------------------------------
// genomic axis with optional intron compression
// ---------------------------------------------------------------------------

export interface Segment {
  start:     number   // inclusive genomic
  end:       number   // inclusive genomic
  exonic:    boolean
  x:         number   // left pixel
  width:     number
}

export interface Scale {
  segments: Segment[]
  width:    number
  /** genomic position -> pixel, or null when the position falls outside every segment */
  toX: (position: number) => number | null
  /** nearest pixel even for positions in a compressed gap, for annotation dots */
  toXClamped: (position: number) => number
}

const INTRON_WIDTH = 14   // fixed pixels per compressed intron
const MIN_EXON_WIDTH = 2

/** Exon intervals in GRCh38 coordinates, using lifted values for GRCh37 transcripts. */
export function exonsOn38(t: TranscriptRecord): [number, number][] {
  if (t.assembly === 'GRCh38') {
    return t.exon_starts.map((s, i) => [s, t.exon_ends[i]] as [number, number])
  }
  if (t.lifted_exon_starts && t.lifted_exon_ends) {
    return t.lifted_exon_starts.map((s, i) => [s, t.lifted_exon_ends![i]] as [number, number])
  }
  return []
}

export function cdsOn38(t: TranscriptRecord): [number | null, number | null] {
  if (t.assembly === 'GRCh38') return [t.cds_start, t.cds_end]
  return [t.lifted_cds_start ?? null, t.lifted_cds_end ?? null]
}

/** Merge overlapping intervals; the union defines the exonic parts of the axis. */
export function mergeIntervals(intervals: [number, number][]): [number, number][] {
  if (!intervals.length) return []
  const sorted = [...intervals].sort((a, b) => a[0] - b[0])
  const out: [number, number][] = [sorted[0].slice() as [number, number]]
  for (const [s, e] of sorted.slice(1)) {
    const last = out[out.length - 1]
    if (s <= last[1] + 1) last[1] = Math.max(last[1], e)
    else out.push([s, e])
  }
  return out
}

/**
 * Build the drawing scale.
 *
 * In compressed mode each intron collapses to a fixed width so the exon structure stays
 * readable on genes that are mostly intron. Annotations inside a compressed intron are
 * still placed proportionally within that block rather than dropped -- otherwise enabling
 * the germline intronic track would show nothing, since those variants are deep intronic
 * by definition.
 */
export function buildScale(
  exonUnion: [number, number][],
  locusStart: number,
  locusEnd: number,
  width: number,
  compressIntrons: boolean,
): Scale {
  const segments: Segment[] = []
  if (!exonUnion.length) {
    segments.push({ start: locusStart, end: locusEnd, exonic: false, x: 0, width })
  } else {
    let cursor = locusStart
    for (const [s, e] of exonUnion) {
      if (s > cursor) segments.push({ start: cursor, end: s - 1, exonic: false, x: 0, width: 0 })
      segments.push({ start: s, end: e, exonic: true, x: 0, width: 0 })
      cursor = e + 1
    }
    if (cursor <= locusEnd) {
      segments.push({ start: cursor, end: locusEnd, exonic: false, x: 0, width: 0 })
    }
  }

  const span = (seg: Segment) => seg.end - seg.start + 1
  const exonicBases = segments.filter(s => s.exonic).reduce((n, s) => n + span(s), 0)
  const intronic = segments.filter(s => !s.exonic)

  if (compressIntrons) {
    const introns = intronic.length * INTRON_WIDTH
    const available = Math.max(width - introns, width * 0.3)
    const perBase = exonicBases ? available / exonicBases : 0
    let x = 0
    for (const seg of segments) {
      seg.x = x
      seg.width = seg.exonic
        ? Math.max(span(seg) * perBase, MIN_EXON_WIDTH)
        : INTRON_WIDTH
      x += seg.width
    }
  } else {
    const total = locusEnd - locusStart + 1
    const perBase = total ? width / total : 0
    for (const seg of segments) {
      seg.x = (seg.start - locusStart) * perBase
      seg.width = Math.max(span(seg) * perBase, seg.exonic ? MIN_EXON_WIDTH : 0)
    }
  }

  const actualWidth = segments.length
    ? segments[segments.length - 1].x + segments[segments.length - 1].width
    : width

  const locate = (position: number): number | null => {
    for (const seg of segments) {
      if (position >= seg.start && position <= seg.end) {
        const frac = span(seg) > 1 ? (position - seg.start) / (span(seg) - 1) : 0
        return seg.x + frac * seg.width
      }
    }
    return null
  }

  return {
    segments,
    width: actualWidth,
    toX: locate,
    toXClamped: (position: number) => {
      const found = locate(position)
      if (found !== null) return found
      return position < (segments[0]?.start ?? 0) ? 0 : actualWidth
    },
  }
}

// ---------------------------------------------------------------------------
// codon <-> genomic
// ---------------------------------------------------------------------------

/**
 * Genomic position of the first base of a 1-based codon, in GRCh38 coordinates.
 *
 * OncoKB alterations and cancer hotspots are curated in protein coordinates, so placing
 * them on a genomic axis means walking the CDS in transcription order.
 */
export function codonToGenomic(t: TranscriptRecord, codon: number): number | null {
  const [cdsStart, cdsEnd] = cdsOn38(t)
  if (!cdsStart || !cdsEnd || codon < 1) return null
  const exons = exonsOn38(t)
  if (!exons.length) return null

  const coding: [number, number][] = []
  for (const [s, e] of exons) {
    const lo = Math.max(s, cdsStart), hi = Math.min(e, cdsEnd)
    if (lo <= hi) coding.push([lo, hi])
  }
  if (!coding.length) return null
  coding.sort((a, b) => a[0] - b[0])
  if (t.strand === '-') coding.reverse()

  let offset = (codon - 1) * 3
  for (const [s, e] of coding) {
    const length = e - s + 1
    if (offset < length) {
      return t.strand === '-' ? e - offset : s + offset
    }
    offset -= length
  }
  return null
}

/** Inverse of codonToGenomic: which codon a genomic position sits in, if any. */
export function genomicToCodon(t: TranscriptRecord, position: number): number | null {
  const [cdsStart, cdsEnd] = cdsOn38(t)
  if (!cdsStart || !cdsEnd || position < cdsStart || position > cdsEnd) return null
  const exons = exonsOn38(t)
  const coding: [number, number][] = []
  for (const [s, e] of exons) {
    const lo = Math.max(s, cdsStart), hi = Math.min(e, cdsEnd)
    if (lo <= hi) coding.push([lo, hi])
  }
  coding.sort((a, b) => a[0] - b[0])
  if (t.strand === '-') coding.reverse()

  let offset = 0
  for (const [s, e] of coding) {
    if (position >= s && position <= e) {
      const within = t.strand === '-' ? e - position : position - s
      return Math.floor((offset + within) / 3) + 1
    }
    offset += e - s + 1
  }
  return null
}

// ---------------------------------------------------------------------------
// display
// ---------------------------------------------------------------------------

export const CLINVAR_CLASSES = [
  'pathogenic', 'likely_pathogenic', 'conflicting',
  'uncertain', 'likely_benign', 'benign', 'other',
] as const

export const CLINVAR_COLORS: Record<string, string> = {
  pathogenic:        '#dc2626',
  likely_pathogenic: '#f97316',
  conflicting:       '#a855f7',
  uncertain:         '#9ca3af',
  likely_benign:     '#60a5fa',
  benign:            '#2563eb',
  other:             '#d1d5db',
}

export const CLINVAR_LABELS: Record<string, string> = {
  pathogenic:        'Pathogenic',
  likely_pathogenic: 'Likely pathogenic',
  conflicting:       'Conflicting',
  uncertain:         'Uncertain significance',
  likely_benign:     'Likely benign',
  benign:            'Benign',
  other:             'Other',
}

export const WARNING_STYLE: Record<Warning['level'], string> = {
  high:   'border-red-300 bg-red-50 text-red-900',
  medium: 'border-amber-300 bg-amber-50 text-amber-900',
  low:    'border-gray-300 bg-gray-50 text-gray-700',
}

/** The mark appended to an auto-completed transcript version, explained. */
export function markTooltip(mark: '' | '*' | '!', assembly?: string): string {
  if (mark === '*') return 'Version auto-completed from another isoform list or from Ensembl'
  if (mark === '!') {
    return 'No version was recorded anywhere for this accession. The version shown is the '
      + `one carried by ${assembly === 'GRCh37'
          ? 'RefSeq GRCh37.p13 (Annotation Release 105)'
          : assembly === 'GRCh38'
            ? 'RefSeq GRCh38.p14 (Annotation Release 110)'
            : "the assembly's own RefSeq annotation release"}`
      + '. A version bump can change the protein, so treat any comparison involving this '
      + 'transcript with caution.'
  }
  return ''
}

export function maneLabel(status: ManeStatus): string {
  if (status === 'mane_select') return 'MANE Select'
  if (status === 'mane_plus_clinical') return 'MANE Plus Clinical'
  return ''
}
