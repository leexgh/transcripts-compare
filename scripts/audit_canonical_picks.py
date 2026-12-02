#!/usr/bin/env python3
"""Pre-step 7: replay the canonical-pick rules over isoform_overrides_at_mskcc_grch38.

The stated rules read as a seven-step ladder, but the file says otherwise: 854 of 889 picks
are MANE Select, 4 are MANE Plus Clinical, 24 are not MANE and 7 have no transcript -- and
every one of the 28 deviations carries a curation note, while 819 MANE Select picks carry
none. So the rules behave as exception tests against a MANE Select default, and that is how
they are replayed here.

For each gene this collects the evidence the rules turn on -- protein identity against the
clinical GRCh37 transcript, OncoKB and hotspot position preservation, pathogenic ClinVar
counts, baitset coverage, length, GTEx expression -- and then asks which rule, if any,
accounts for the transcript that was actually chosen.

Position preservation is computed from a difflib alignment of the two protein sequences, so
"preserved" means the annotated residue maps to the same codon number, "shifted" means it
maps to a different one, and "lost" means it has no counterpart at all. That distinction is
the one the curation notes care about most (CD79B, PTPRT, TCF3 were all decided on it).

Output: files/output/canonical_pick_audit_grch38.tsv, one row per gene, plus a summary of
how many picks each rule explains and which remain unexplained.

Usage:
  python3 scripts/audit_canonical_picks.py
"""
from __future__ import annotations

import csv
import os
import re
import sys
from collections import defaultdict
from difflib import SequenceMatcher

csv.field_size_limit(10_000_000)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FILES = os.path.join(ROOT, "files")
OUT_DIR = os.path.join(FILES, "output")
HARM = os.path.join(FILES, "harmonized")

OVERRIDES = os.path.join(HARM, "isoform", "isoform_overrides_at_mskcc_grch38.txt")
MANE = os.path.join(HARM, "isoform", "MANE.GRCh38.v1.2.summary.txt")
PANEL = os.path.join(FILES, "isoform", "clinical", "output",
                     "combined_gene_panels_final.tsv")
ONCOKB_VARIANTS = os.path.join(FILES, "annotations", "oncokb", "output",
                               "oncokb_variants_merged.tsv")
HOTSPOTS = os.path.join(HARM, "annotations", "cancer_hotspots",
                        "hotspots_v2_v3_and_3d_grch38.txt")
GTEX = os.path.join(FILES, "annotations", "gtex",
                    "gtex_transcript_expression_grch38.tsv")
ANNOTATION_SUMMARY = os.path.join(OUT_DIR, "transcript_annotation_summary_grch38.tsv")
MODELS = os.path.join(OUT_DIR, "transcript_models_grch38.tsv")
OUT = os.path.join(OUT_DIR, "canonical_pick_audit_grch38.tsv")

# A MANE pick is still "explained by rule 1" when it differs from the clinical protein by
# at most this many residues and nothing is annotated at the differing positions. The
# curation notes accept exactly this (ATRX Q929, BRCA2 V2466, HNF1A 560, PMS2 541, TEK P346).
SMALL_DIFF_TOLERANCE = 3

PROTEIN_RE = re.compile(r"^[A-Z*]?(\d+)")


def read_tsv(path, required=True):
    if not os.path.exists(path):
        if required:
            sys.exit(f"missing {path}")
        print(f"  [WARN] missing {path}; related evidence will be blank", file=sys.stderr)
        return []
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_proteins(name, id_col):
    """Version-aware; see lib_ids.ProteinIndex."""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from lib_ids import load_protein_index
    return load_protein_index(os.path.join(OUT_DIR, name), id_col)


def position_map(a, b):
    """Map 1-based residue positions of a onto b, via matching blocks."""
    mapping = {}
    for block in SequenceMatcher(None, a, b, autojunk=False).get_matching_blocks():
        for k in range(block.size):
            mapping[block.a + k + 1] = block.b + k + 1
    return mapping


def compare_positions(reference, candidate, positions):
    """-> (preserved, shifted, lost) counts for annotated residue positions."""
    if not positions:
        return 0, 0, 0
    if reference == candidate:
        return len(positions), 0, 0
    mapping = position_map(reference, candidate)
    preserved = shifted = lost = 0
    for p in positions:
        target = mapping.get(p)
        if target is None:
            lost += 1
        elif target == p:
            preserved += 1
        else:
            shifted += 1
    return preserved, shifted, lost


def protein_diff_count(a, b):
    """Residues that differ under alignment; None when either sequence is missing."""
    if not a or not b:
        return None
    if a == b:
        return 0
    matched = sum(block.size for block
                  in SequenceMatcher(None, a, b, autojunk=False).get_matching_blocks())
    return max(len(a), len(b)) - matched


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
    overrides = read_tsv(OVERRIDES)
    mane_rows = read_tsv(MANE)
    panel = {r["current_gene_symbol"]: r for r in read_tsv(PANEL)}
    models = read_tsv(MODELS)
    summary_rows = read_tsv(ANNOTATION_SUMMARY, required=False)
    gtex_rows = read_tsv(GTEX, required=False)

    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from lib_ids import load_refseq_protein_index
    enst38 = load_proteins("ensembl_transcripts_grch38.tsv", "ensembl_transcript_id")
    nm37 = load_refseq_protein_index(OUT_DIR, "GRCh37")

    mane_by_gene = defaultdict(dict)
    for r in mane_rows:
        status = "select" if r["MANE_status"] == "MANE Select" else "plus_clinical"
        mane_by_gene[r["current_gene_symbol"]][status] = r["Ensembl_nuc"]

    model_by_base = newest_by_base(r for r in models if r["source"] == "ensembl")
    summary_by_base = {r["transcript_base"]: r for r in summary_rows
                       if r.get("source") == "ensembl"}
    gtex_by_base = {}
    for r in gtex_rows:
        gtex_by_base[r["transcript_base"]] = float(r["mean_tpm"] or 0)

    # Annotated protein positions per gene, from OncoKB and cancer hotspots.
    oncokb_positions = defaultdict(set)
    for r in read_tsv(ONCOKB_VARIANTS, required=False):
        m = PROTEIN_RE.match((r.get("Protein Change") or "").strip())
        if m:
            oncokb_positions[r["current_gene_symbol"]].add(int(m.group(1)))
    hotspot_positions = defaultdict(set)
    for r in read_tsv(HOTSPOTS, required=False):
        pos = (r.get("amino_acid_position") or "").strip()
        if pos.isdigit():
            hotspot_positions[r["current_gene_symbol"]].add(int(pos))

    rows, verdicts = [], defaultdict(int)
    for ov in overrides:
        gene = ov["current_gene_symbol"]
        pick = ov["enst_id"]          # keep the version: sequences are keyed on it
        mane_select = mane_by_gene.get(gene, {}).get("select", "")
        mane_plus = mane_by_gene.get(gene, {}).get("plus_clinical", "")

        clinical_nm = ""
        if gene in panel:
            clinical_nm = (panel[gene].get("clinical_refseq") or "").rstrip("*!")
        clinical_protein = nm37.get(clinical_nm, "")
        pick_protein = enst38.get(pick, "")
        mane_protein = enst38.get(mane_select, "")

        positions = oncokb_positions.get(gene, set()) | hotspot_positions.get(gene, set())
        # Measured against the clinical protein, because that is the frame the OncoKB and
        # hotspot positions were curated in.
        pick_pres, pick_shift, pick_lost = compare_positions(
            clinical_protein, pick_protein, positions) if clinical_protein else (0, 0, 0)
        mane_pres, mane_shift, mane_lost = compare_positions(
            clinical_protein, mane_protein, positions) if clinical_protein else (0, 0, 0)

        # Model and summary tables are keyed by accession; only sequences need versions.
        pick_model = model_by_base.get(pick.split(".")[0], {})
        mane_model = model_by_base.get(mane_select.split(".")[0], {})
        pick_sum = summary_by_base.get(pick.split(".")[0], {})
        mane_sum = summary_by_base.get(mane_select.split(".")[0], {})

        is_mane = bool(pick) and pick.split(".")[0] == mane_select.split(".")[0]
        is_mane_plus = bool(pick) and pick.split(".")[0] == mane_plus.split(".")[0]
        diff_vs_clinical = protein_diff_count(pick_protein, clinical_protein)
        mane_diff_vs_clinical = protein_diff_count(mane_protein, clinical_protein)

        # ---- which rule accounts for this pick ----
        if not pick:
            verdict, rule = "no transcript", "n/a"
        elif is_mane:
            if diff_vs_clinical == 0:
                verdict, rule = "explained", "1 MANE Select protein matches clinical"
            elif not clinical_protein:
                verdict, rule = "explained", "1 MANE Select default, no clinical protein"
            elif diff_vs_clinical is not None and diff_vs_clinical <= SMALL_DIFF_TOLERANCE \
                    and pick_shift == 0 and pick_lost == 0:
                verdict, rule = "explained", "1 MANE Select, small diff, nothing annotated"
            elif pick_lost == 0 and pick_shift == 0:
                verdict, rule = "explained", "1 MANE Select, no annotated position moved"
            elif (pick_model.get("protein_length") and mane_model.get("protein_length")
                  and pick_lost <= mane_lost):
                verdict, rule = "explained", "1 MANE Select accepted despite shifts"
            else:
                verdict, rule = "unexplained", "MANE Select but annotations move"
        else:
            # Deviations: test the exceptions in the order the notes actually follow.
            if is_mane_plus and (mane_lost > pick_lost or mane_shift > pick_shift):
                verdict, rule = "explained", "2 MANE Plus Clinical preserves annotations"
            elif mane_lost > pick_lost:
                verdict, rule = "explained", "2 avoids losing OncoKB/hotspot positions"
            elif mane_shift > pick_shift:
                verdict, rule = "explained", "2 avoids shifting OncoKB/hotspot positions"
            elif (pick_sum.get("clinvar_path_lp_coding") and mane_sum.get(
                    "clinvar_path_lp_coding") and int(pick_sum["clinvar_path_lp_coding"])
                    > int(mane_sum["clinvar_path_lp_coding"])):
                verdict, rule = "explained", "3 keeps more pathogenic ClinVar"
            elif diff_vs_clinical == 0 and mane_diff_vs_clinical not in (0, None):
                verdict, rule = "explained", "5 identical to clinical where MANE is not"
            elif (pick_protein and mane_protein
                  and len(pick_protein) > len(mane_protein)):
                verdict, rule = "explained", "6 longer than MANE"
            elif (gtex_by_base.get(pick.split(".")[0], 0)
                  > gtex_by_base.get(mane_select.split(".")[0], 0)
                  and gtex_by_base.get(pick.split(".")[0], 0) > 0):
                verdict, rule = "explained", "7 higher GTEx expression"
            elif not mane_select:
                verdict, rule = "explained", "no MANE transcript exists"
            else:
                verdict, rule = "unexplained", "deviates from MANE with no rule matched"
        verdicts[(verdict, rule)] += 1

        rows.append({
            "gene": gene, "hgnc_id": ov["hgnc_id"],
            "picked_enst": pick, "picked_refseq": ov["refseq_id"],
            "mane_select_enst": mane_select, "mane_plus_clinical_enst": mane_plus,
            "pick_is_mane_select": "TRUE" if is_mane else "FALSE",
            "pick_is_mane_plus_clinical": "TRUE" if is_mane_plus else "FALSE",
            "clinical_refseq_grch37": clinical_nm,
            "pick_protein_length": len(pick_protein) or "",
            "mane_protein_length": len(mane_protein) or "",
            "clinical_protein_length": len(clinical_protein) or "",
            "pick_vs_clinical_diff": "" if diff_vs_clinical is None else diff_vs_clinical,
            "mane_vs_clinical_diff": ("" if mane_diff_vs_clinical is None
                                      else mane_diff_vs_clinical),
            "annotated_positions": len(positions),
            "pick_positions_preserved": pick_pres,
            "pick_positions_shifted": pick_shift,
            "pick_positions_lost": pick_lost,
            "mane_positions_preserved": mane_pres,
            "mane_positions_shifted": mane_shift,
            "mane_positions_lost": mane_lost,
            "pick_clinvar_path_lp_coding": pick_sum.get("clinvar_path_lp_coding", ""),
            "mane_clinvar_path_lp_coding": mane_sum.get("clinvar_path_lp_coding", ""),
            "pick_baitset_covered_fraction":
                pick_sum.get("baitset_padded_covered_fraction", ""),
            "mane_baitset_covered_fraction":
                mane_sum.get("baitset_padded_covered_fraction", ""),
            "pick_gtex_mean_tpm": gtex_by_base.get(pick.split(".")[0], ""),
            "mane_gtex_mean_tpm": gtex_by_base.get(mane_select.split(".")[0], ""),
            "pick_exon_count": pick_model.get("exon_count", ""),
            "mane_exon_count": mane_model.get("exon_count", ""),
            "has_curation_note": "TRUE" if (ov.get("note") or "").strip() else "FALSE",
            "curation_note": (ov.get("note") or "").strip(),
            "verdict": verdict, "rule": rule,
        })

    rows.sort(key=lambda r: (r["verdict"] != "unexplained", r["gene"]))
    with open(OUT, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    print(f"\naudited {len(rows)} rows -> {os.path.relpath(OUT, ROOT)}\n")
    for (verdict, rule), n in sorted(verdicts.items(), key=lambda kv: (kv[0][0], -kv[1])):
        print(f"  {verdict:<12} {rule:<48} {n}")
    unexplained = [r for r in rows if r["verdict"] == "unexplained"]
    print(f"\n  explained: {sum(1 for r in rows if r['verdict'] == 'explained')}"
          f" | unexplained: {len(unexplained)}"
          f" | no transcript: {sum(1 for r in rows if r['verdict'] == 'no transcript')}")
    if unexplained:
        print("\n  unexplained picks:")
        for r in unexplained:
            print(f"    {r['gene']:<12} pick={r['picked_enst']:<20} "
                  f"mane={r['mane_select_enst']:<18} "
                  f"shift={r['pick_positions_shifted']}/{r['mane_positions_shifted']} "
                  f"lost={r['pick_positions_lost']}/{r['mane_positions_lost']} "
                  f"note={'yes' if r['has_curation_note'] == 'TRUE' else 'no'}")


if __name__ == "__main__":
    main()
