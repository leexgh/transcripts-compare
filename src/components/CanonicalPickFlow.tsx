import React, { useState } from 'react'

/**
 * How a GRCh38 transcript becomes canonical.
 *
 * Drawn as a default plus exception tests rather than a seven-step ladder, because that is
 * what isoform_overrides_at_mskcc_grch38.txt actually shows: 854 of 889 picks are MANE
 * Select, and every one of the 28 deviations carries a curation note while 819 MANE Select
 * picks carry none. The counts below come from scripts/audit_canonical_picks.py, which
 * replays these rules over all 889 rows.
 */

interface Step {
  id:       string
  title:    string
  detail:   string
  count:    number
  tone:     'default' | 'veto' | 'prefer' | 'tiebreak'
}

const STEPS: Step[] = [
  {
    id: 'veto-annotations',
    title: 'Would the switch lose or move an OncoKB variant or cancer hotspot?',
    detail:
      'The strongest override. A shifted codon is treated almost as seriously as a lost '
      + 'one, because every curated position would have to be renumbered. Decided CD79B, '
      + 'PTPRT, TCF3, TCF7L2, TBX3, MITF and NADK.',
    count: 13,
    tone: 'veto',
  },
  {
    id: 'veto-clinvar',
    title: 'Would it lose a pathogenic or likely pathogenic ClinVar variant?',
    detail:
      'A veto on loss, not a preference for "more". Decided CSDE1, REL and NTHL1.',
    count: 3,
    tone: 'veto',
  },
  {
    id: 'baitset',
    title: 'Is the extra sequence actually covered by the baitset?',
    detail:
      'A precondition rather than a tiebreak: length that is not captured cannot be '
      + 'called, so it does not count as a gain. Permitted the switch for CIC, CYLD, '
      + 'ETV1, FYN and PIK3C2G, and blocked it for EPHA5 and PTPRT.',
    count: 0,
    tone: 'prefer',
  },
  {
    id: 'clinical-identity',
    title: 'Is a candidate protein-identical to the clinical GRCh37 transcript?',
    detail:
      'Much stronger in practice than its position in the written rules suggests. '
      + 'Decided ATXN7, BBC3, EPHA5, GAB1, GSK3B, IGF1, IGF2, MYCL and TBX3.',
    count: 9,
    tone: 'prefer',
  },
  {
    id: 'longer',
    title: 'Is one candidate longer, with nothing lost?',
    detail: 'Decided MGA, VEGFA, ARID1B, KDM6A and PBRM1.',
    count: 0,
    tone: 'prefer',
  },
  {
    id: 'expression',
    title: 'Which is more highly expressed in GTEx?',
    detail:
      'A genuine tiebreak once nothing is lost. Decided RAC1, DNMT1, EIF4E, CSDE1, '
      + 'RAD51B and ROS1.',
    count: 3,
    tone: 'tiebreak',
  },
  {
    id: 'stability',
    title: 'Otherwise keep MANE, or keep the incumbent.',
    detail:
      'MANE is preferred as the more stable long-term identifier (INPP4A, SETDB1). If a '
      + 'switch gains nothing, the existing clinical or OncoKB transcript stays (GAB1, '
      + 'GSK3B).',
    count: 0,
    tone: 'tiebreak',
  },
]

const TONE_STYLES: Record<Step['tone'], string> = {
  default:  'border-blue-300 bg-blue-50',
  veto:     'border-red-300 bg-red-50',
  prefer:   'border-amber-300 bg-amber-50',
  tiebreak: 'border-gray-300 bg-gray-50',
}

export default function CanonicalPickFlow() {
  const [open, setOpen] = useState(false)
  const [active, setActive] = useState<string | null>(null)

  return (
    <section className="border-b bg-white">
      <button
        onClick={() => setOpen(o => !o)}
        className="w-full flex items-center gap-2 px-4 py-2 text-left hover:bg-gray-50"
      >
        <span className={`text-gray-400 transition-transform ${open ? 'rotate-90' : ''}`}>▶</span>
        <span className="text-sm font-semibold text-gray-800">
          How a GRCh38 transcript is chosen as canonical
        </span>
        <span className="text-xs text-gray-500">
          MANE Select by default · 28 of 889 genes deviate
        </span>
      </button>

      {open && (
        <div className="px-4 pb-4">
          <div className="flex flex-wrap items-stretch gap-2">
            <div className="flex-none w-56 rounded border-2 border-blue-400 bg-blue-50 p-3">
              <div className="text-xs font-semibold uppercase tracking-wide text-blue-700">
                Start
              </div>
              <div className="mt-1 text-sm font-medium text-gray-900">
                Take MANE Select
              </div>
              <div className="mt-1 text-xs text-gray-600">
                Accepted outright when its protein matches the clinical GRCh37 transcript,
                or differs by a residue or two with nothing annotated there.
              </div>
              <div className="mt-2 text-xs font-semibold text-blue-700">
                854 of 889 genes
              </div>
            </div>

            <div className="flex items-center text-gray-400 text-xl px-1">→</div>

            <div className="flex-1 min-w-[320px]">
              <div className="text-xs text-gray-600 mb-2">
                Otherwise the exception tests run in this order. The first one that fires
                decides, and the result is recorded in the gene&apos;s note.
              </div>
              <ol className="space-y-1">
                {STEPS.map((step, i) => (
                  <li key={step.id}>
                    <button
                      onClick={() => setActive(active === step.id ? null : step.id)}
                      className={`w-full text-left rounded border px-3 py-1.5 text-xs hover:brightness-95 ${TONE_STYLES[step.tone]}`}
                    >
                      <div className="flex items-start gap-2">
                        <span className="font-mono text-gray-500">{i + 1}</span>
                        <span className="flex-1 font-medium text-gray-900">{step.title}</span>
                        {step.count > 0 && (
                          <span className="flex-none rounded-full bg-white px-2 py-0.5 text-[10px] font-semibold text-gray-700 border">
                            {step.count} genes
                          </span>
                        )}
                      </div>
                      {active === step.id && (
                        <p className="mt-1.5 pl-5 text-gray-700 leading-relaxed">{step.detail}</p>
                      )}
                    </button>
                  </li>
                ))}
              </ol>
            </div>
          </div>

          <p className="mt-3 text-xs text-gray-500 leading-relaxed">
            Only <code className="font-mono">isoform_overrides_at_mskcc_grch38.txt</code> is
            manually curated; every other list is inherited or derived. Replaying these rules
            over all 889 rows accounts for all 882 picks that have a transcript (7 genes have
            none). Three picks accept shifted annotation positions without a curation note —
            MUTYH (52 positions, −28 offset), MYH11 (2) and HSP90AA1 (1).
          </p>
        </div>
      )}
    </section>
  )
}
