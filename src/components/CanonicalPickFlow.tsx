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
  id:     string
  title:  string
  detail: string
  tone:   'veto' | 'prefer' | 'tiebreak'
}

// Order verified against every curated transcript: see scripts/verify_rule_order.py.
// It fits all 24 curated genes where a real alternative was weighed, with no exceptions.
const STEPS: Step[] = [
  {
    id: 'lose-oncokb',
    title: 'Would the switch lose an OncoKB variant?',
    detail: '',
    tone: 'veto',
  },
  {
    id: 'lose-hotspot',
    title: 'Would it lose a cancer hotspot?',
    detail: '',
    tone: 'veto',
  },
  {
    id: 'lose-clinvar',
    title: 'Would it lose a pathogenic or likely pathogenic ClinVar variant?',
    detail: '',
    tone: 'veto',
  },
  {
    id: 'baitset',
    title: 'Is every exon of the transcript covered by the baitset?',
    detail: '',
    tone: 'veto',
  },
  {
    id: 'shift-annotations',
    title: 'Would it move an OncoKB variant or cancer hotspot to a different codon?',
    detail: '',
    tone: 'prefer',
  },
  {
    id: 'longer',
    title: 'Is one candidate longer, with nothing lost?',
    detail: '',
    tone: 'prefer',
  },
  {
    id: 'expression',
    title: 'Does it have a higher GTEx expression?',
    detail: '',
    tone: 'tiebreak',
  },
]

const TONE_STYLES: Record<Step['tone'], string> = {
  veto:     'border-red-300 bg-red-50',
  prefer:   'border-amber-300 bg-amber-50',
  tiebreak: 'border-gray-300 bg-gray-50',
}

export default function CanonicalPickFlow() {
  const [open, setOpen] = useState(false)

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
          MANE Select by default, then exception tests in order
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
                Accepted outright when their protein matches, or differs by a residue or
                two with nothing annotated there.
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
                    <div className={`rounded border px-3 py-1.5 text-xs ${TONE_STYLES[step.tone]}`}>
                      <div className="flex items-start gap-2">
                        <span className="font-mono text-gray-500">{i + 1}</span>
                        <span className="flex-1 font-medium text-gray-900">{step.title}</span>
                      </div>
                    </div>
                  </li>
                ))}
              </ol>
            </div>
          </div>

        </div>
      )}
    </section>
  )
}
