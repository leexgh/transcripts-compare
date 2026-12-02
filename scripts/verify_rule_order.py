#!/usr/bin/env python3
"""Test the stated priority order against every manually curated GRCh38 transcript.

The order under test, as specified:

    tier 1   keep OncoKB variants AND keep cancer hotspots AND baitset coverage
    tier 2   longer transcript
    tier 3   keep pathogenic/likely pathogenic ClinVar AND GTEx expression
             AND identical protein to the clinical GRCh37 transcript
    tier 4   stability (prefer MANE, else keep the incumbent)

A tier order is testable like this: compare the chosen transcript against the alternative
it was weighed against (MANE Select, or the chosen one when the pick *is* MANE), find the
highest tier on which the two differ, and check that the chosen transcript is the winner on
that tier. If a gene is decided on a lower tier while losing on a higher one, the order
does not hold for that gene.

Only the 63 genes carrying a curator note are judged, because those are the ones where a
human actually weighed the alternatives and left a record of the reasoning. The rest were
taken as MANE Select without a decision being made.

Output: files/output/rule_order_verification.tsv
"""
from __future__ import annotations

import csv
import os
import sys
from collections import defaultdict
from difflib import SequenceMatcher

csv.field_size_limit(10_000_000)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FILES = os.path.join(ROOT, "files")
OUT_DIR = os.path.join(FILES, "output")
HARM = os.path.join(FILES, "harmonized")
OUT = os.path.join(OUT_DIR, "rule_order_verification.tsv")

TIERS = [
    ("1", "OncoKB + hotspots + baitset"),
    ("2", "longer"),
    ("3", "ClinVar + expression + identical to clinical"),
    ("4", "stability / MANE"),
]


def read_tsv(path, required=True):
    if not os.path.exists(path):
        if required:
            sys.exit(f"missing {path}")
        return []
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_proteins(name, id_col):
    out = {}
    with open(os.path.join(OUT_DIR, name), encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            out[row[id_col]] = row["protein_sequence"] or ""
    return out


def position_map(a, b):
    out = {}
    for bl in SequenceMatcher(None, a, b, autojunk=False).get_matching_blocks():
        for k in range(bl.size):
            out[bl.a + k + 1] = bl.b + k + 1
    return out


def keeps(reference, candidate, positions):
    """(preserved, moved_or_lost) for annotated residue positions."""
    if not positions or not reference or not candidate:
        return 0, 0
    if reference == candidate:
        return len(positions), 0
    mapping = position_map(reference, candidate)
    good = sum(1 for p in positions if mapping.get(p) == p)
    return good, len(positions) - good


def newest_by_base(rows):
    """One row per accession, the highest version. Several versions of one accession can
    now be modelled, and a plain dict comprehension let sort order decide which won --
    string order, so ENST...9 beat ENST...10."""
    out = {}
    for row in rows:
        base = row["transcript_base"]
        _, _, version = (row.get("transcript_id") or "").partition(".")
        version = int(version) if version.isdigit() else 0
        kept = out.get(base)
        if kept is None or version > kept[0]:
            out[base] = (version, row)
    return {base: row for base, (_, row) in out.items()}


def main():
    overrides = read_tsv(os.path.join(HARM, "isoform",
                                      "isoform_overrides_at_mskcc_grch38.txt"))
    enst = load_proteins("ensembl_transcripts_grch38.tsv", "ensembl_transcript_id")
    nm37 = load_proteins("refseq_transcripts_grch37.tsv", "refseq_transcript_id")

    mane = {}
    for r in read_tsv(os.path.join(HARM, "isoform", "MANE.GRCh38.v1.2.summary.txt")):
        if r["MANE_status"] == "MANE Select":
            mane[r["current_gene_symbol"]] = r["Ensembl_nuc"]

    panel = {r["current_gene_symbol"]: r
             for r in read_tsv(os.path.join(FILES, "isoform", "clinical", "output",
                                            "combined_gene_panels_final.tsv"))}
    summary = newest_by_base(
        r for r in read_tsv(os.path.join(
            OUT_DIR, "transcript_annotation_summary_grch38.tsv"), False)
        if r.get("source") == "ensembl")
    gtex = {}
    for r in read_tsv(os.path.join(FILES, "annotations", "gtex",
                                   "gtex_transcript_expression_grch38.tsv"), False):
        gtex[r["transcript_base"]] = float(r["mean_tpm"] or 0)

    oncokb_pos, hotspot_pos = defaultdict(set), defaultdict(set)
    import re
    pat = re.compile(r"^[A-Z](\d+)")
    for r in read_tsv(os.path.join(FILES, "annotations", "oncokb", "output",
                                   "oncokb_variants_merged.tsv"), False):
        m = pat.match((r.get("Protein Change") or "").strip())
        if m:
            oncokb_pos[r["current_gene_symbol"]].add(int(m.group(1)))
    for r in read_tsv(os.path.join(HARM, "annotations", "cancer_hotspots",
                                   "hotspots_v2_v3_and_3d_grch38.txt"), False):
        p = (r.get("amino_acid_position") or "").strip()
        if p.isdigit():
            hotspot_pos[r["current_gene_symbol"]].add(int(p))

    rows, verdicts = [], defaultdict(int)
    for ov in overrides:
        note = (ov.get("note") or "").strip()
        gene, pick = ov["current_gene_symbol"], ov["enst_id"]
        if not note or not pick:
            continue
        alt = mane.get(gene, "")
        if not alt or alt == pick:
            # Nothing was chosen against: the pick is MANE Select, or MANE has no entry.
            verdicts["no alternative to weigh"] += 1
            rows.append({"gene": gene, "pick": pick, "alternative": alt or "none",
                         "deciding_tier": "", "verdict": "no alternative",
                         "detail": "pick is MANE Select or the gene has no MANE entry",
                         "note": note})
            continue

        pick_seq, alt_seq = enst.get(pick, ""), enst.get(alt, "")
        clinical = nm37.get((panel.get(gene, {}).get("clinical_refseq", "")
                             ).rstrip("*!"), "")
        positions = oncokb_pos.get(gene, set()) | hotspot_pos.get(gene, set())

        pick_keep, pick_move = keeps(clinical, pick_seq, positions)
        alt_keep, alt_move = keeps(clinical, alt_seq, positions)
        pb, ab = pick.split(".")[0], alt.split(".")[0]
        pick_bait = summary.get(pb, {}).get("baitset_exons_untargeted", "")
        alt_bait = summary.get(ab, {}).get("baitset_exons_untargeted", "")
        pick_cv = int(summary.get(pb, {}).get("clinvar_path_lp_coding") or 0)
        alt_cv = int(summary.get(ab, {}).get("clinvar_path_lp_coding") or 0)

        # tier 1: annotations kept, and no exon left untargeted
        t1 = None
        if pick_move != alt_move:
            t1 = pick_move < alt_move
        elif pick_bait != "" and alt_bait != "" and pick_bait != alt_bait:
            t1 = int(pick_bait) < int(alt_bait)
        # tier 2: longer
        t2 = None
        if pick_seq and alt_seq and len(pick_seq) != len(alt_seq):
            t2 = len(pick_seq) > len(alt_seq)
        # tier 3: ClinVar, expression, identity to clinical
        t3 = None
        pick_same = bool(clinical) and pick_seq == clinical
        alt_same = bool(clinical) and alt_seq == clinical
        if pick_same != alt_same:
            t3 = pick_same
        elif pick_cv != alt_cv:
            t3 = pick_cv > alt_cv
        elif gtex.get(pb) is not None and gtex.get(ab) is not None \
                and gtex.get(pb, 0) != gtex.get(ab, 0):
            t3 = gtex.get(pb, 0) > gtex.get(ab, 0)
        # tier 4: stability -- MANE wins by definition, so the pick loses
        t4 = False

        deciding, won = "", None
        for label, value in (("1", t1), ("2", t2), ("3", t3), ("4", t4)):
            if value is not None:
                deciding, won = label, value
                break

        if won is True:
            verdict = "fits"
        elif won is False:
            verdict = "VIOLATES"
        else:
            verdict = "undecidable"
        verdicts[verdict] += 1
        rows.append({
            "gene": gene, "pick": pick, "alternative": alt,
            "deciding_tier": deciding, "verdict": verdict,
            "detail": (f"annotated={len(positions)} "
                       f"moved pick/alt={pick_move}/{alt_move}; "
                       f"untargeted exons pick/alt={pick_bait or '?'}/{alt_bait or '?'}; "
                       f"len pick/alt={len(pick_seq)}/{len(alt_seq)}; "
                       f"clinvarP/LP pick/alt={pick_cv}/{alt_cv}; "
                       f"identical-to-clinical pick/alt={pick_same}/{alt_same}; "
                       f"gtex pick/alt={gtex.get(pb, 0):.2f}/{gtex.get(ab, 0):.2f}"),
            "note": note,
        })

    rows.sort(key=lambda r: (r["verdict"] != "VIOLATES", r["gene"]))
    with open(OUT, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    print("Testing: tier1 OncoKB+hotspots+baitset > tier2 longer > "
          "tier3 ClinVar+expression+identical-to-clinical > tier4 stability\n")
    print(f"curated genes judged: {len(rows)}")
    for k, v in sorted(verdicts.items(), key=lambda kv: -kv[1]):
        print(f"  {k:<26} {v}")
    print(f"\nwrote {os.path.relpath(OUT, ROOT)}\n")
    by_tier = defaultdict(int)
    for r in rows:
        if r["verdict"] == "fits":
            by_tier[r["deciding_tier"]] += 1
    print("genes decided on each tier (where the order holds):")
    for label, name in TIERS:
        if by_tier[label]:
            print(f"  tier {label} ({name}): {by_tier[label]}")
    bad = [r for r in rows if r["verdict"] == "VIOLATES"]
    if bad:
        print(f"\ngenes where the pick loses on its deciding tier ({len(bad)}):")
        for r in bad:
            print(f"\n  {r['gene']}  pick={r['pick']} vs MANE={r['alternative']} "
                  f"(decided on tier {r['deciding_tier']})")
            print(f"    {r['detail']}")
            print(f"    curator said: {r['note'][:170]}")


if __name__ == "__main__":
    main()
