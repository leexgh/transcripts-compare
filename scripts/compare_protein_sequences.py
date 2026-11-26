#!/usr/bin/env python3
"""Compare each gene's MSKCC canonical transcript against its clinical transcript by protein sequence.

MSKCC transcripts come from the genome-nexus-importer GRCh38 export; clinical transcripts come
from Iv7_dmp_isoform_merged_overrides.txt (#isoform_override, mostly RefSeq with a few Ensembl).
Both sides are resolved to a protein sequence through the prebuilt files/output tables, then
compared directly rather than by transcript id, because two different ids frequently encode the
same protein.

Genes are matched on hgnc_id, not symbol -- run scripts/update_gene_symbols.py first so the
clinical file carries one.

Verdicts:
  identical            same protein sequence
  mskcc_longer         mskcc protein is longer
  mskcc_shorter        mskcc protein is shorter
  same_length_differs  equal length, different residues
  missing_*            one side has no sequence available

Usage:
  python3 scripts/compare_protein_sequences.py [--build grch38] [--out FILE]
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
from collections import defaultdict, Counter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FILES = os.path.join(ROOT, "files")
IMPORTER_EXPORT = (
    "/Users/lix2/Documents/GitHub/genome-nexus-importer/data/"
    "grch38_ensembl111/export/ensembl_biomart_canonical_transcripts_per_hgnc.txt"
)
CLINICAL = os.path.join(FILES, "isoform", "Iv7_dmp_isoform_merged_overrides.txt")

NULLS = {"", "na", "n/a", "none", "null", "nan", "."}


def clean(v):
    if v is None:
        return ""
    s = str(v).strip()
    return "" if s.lower() in NULLS else s


def base_id(v):
    return clean(v).split(".", 1)[0]


def load_sequences(build):
    """transcript base id -> protein sequence, from both Ensembl and RefSeq tables."""
    seqs = {}
    tables = [
        (os.path.join(FILES, "output", f"ensembl_transcripts_{build}.tsv"), "ensembl_transcript_id"),
        (os.path.join(FILES, "output", f"refseq_transcripts_{build}.tsv"), "refseq_transcript_id"),
    ]
    for path, id_col in tables:
        if not os.path.exists(path):
            print(f"[WARN] missing {path}", file=sys.stderr)
            continue
        n = 0
        with open(path, encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                tid, seq = base_id(row.get(id_col)), clean(row.get("protein_sequence"))
                if tid and seq and tid not in seqs:
                    seqs[tid] = seq
                    n += 1
        print(f"  {os.path.basename(path)}: {n} transcripts with a protein sequence")
    # The clinical override file is GRCh37-native, so a handful of its Ensembl ids were retired
    # before GRCh38. Fall back to the GRCh37 tables for those, without letting GRCh37 shadow a
    # transcript that does exist in the requested build.
    other = "grch37" if build == "grch38" else "grch38"
    for name, id_col in ((f"ensembl_transcripts_{other}.tsv", "ensembl_transcript_id"),
                         (f"refseq_transcripts_{other}.tsv", "refseq_transcript_id")):
        path = os.path.join(FILES, "output", name)
        if not os.path.exists(path):
            continue
        added = 0
        with open(path, encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                tid, seq = base_id(row.get(id_col)), clean(row.get("protein_sequence"))
                if tid and seq and tid not in seqs:
                    seqs[tid] = seq
                    added += 1
        if added:
            print(f"  {name}: +{added} transcripts absent from {build}")

    # A few clinical RefSeq ids are only in the manual addon file.
    addon = os.path.join(FILES, "input", "refseq_addon.tsv")
    if os.path.exists(addon):
        with open(addon, encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                tid, seq = base_id(row.get("refseq_id")), clean(row.get("protein_sequence"))
                if tid and seq:
                    seqs.setdefault(tid, seq)
    return seqs


def load_clinical():
    """hgnc_id -> list of (clinical transcript id, source symbol)."""
    by_gene = defaultdict(list)
    missing_hgnc = 0
    with open(CLINICAL, encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if "hgnc_id" not in reader.fieldnames:
            sys.exit("Iv7 file has no hgnc_id column - run scripts/update_gene_symbols.py first")
        for row in reader:
            hgnc_id = clean(row.get("hgnc_id"))
            tid = clean(row.get("#isoform_override"))
            if not tid:
                continue
            if not hgnc_id:
                missing_hgnc += 1
                continue
            by_gene[hgnc_id].append((tid, clean(row.get("current_gene_symbol"))))
    if missing_hgnc:
        print(f"  [WARN] {missing_hgnc} clinical rows had no hgnc_id", file=sys.stderr)
    return by_gene


def load_mskcc():
    """hgnc_id -> (symbol, mskcc transcript base id, explanation)."""
    out = {}
    with open(IMPORTER_EXPORT, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            hgnc_id = clean(row.get("hgnc_id"))
            tid = base_id(row.get("mskcc_canonical_transcript"))
            if hgnc_id and tid:
                out[hgnc_id] = (clean(row.get("hgnc_symbol")), tid,
                                clean(row.get("mskcc_canonical_transcript_explanation")))
    return out


def verdict(mskcc_seq, clinical_seq):
    if not mskcc_seq and not clinical_seq:
        return "missing_both"
    if not mskcc_seq:
        return "missing_mskcc_seq"
    if not clinical_seq:
        return "missing_clinical_seq"
    if mskcc_seq == clinical_seq:
        return "identical"
    if len(mskcc_seq) > len(clinical_seq):
        return "mskcc_longer"
    if len(mskcc_seq) < len(clinical_seq):
        return "mskcc_shorter"
    return "same_length_differs"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--build", default="grch38", choices=["grch37", "grch38"])
    ap.add_argument("--out", default=os.path.join(FILES, "output", "mskcc_vs_clinical_protein.tsv"))
    args = ap.parse_args()

    print("Loading protein sequences...")
    seqs = load_sequences(args.build)
    print(f"  total distinct transcripts: {len(seqs)}")
    clinical = load_clinical()
    mskcc = load_mskcc()
    print(f"clinical genes: {len(clinical)}   mskcc genes with a transcript: {len(mskcc)}")

    rows, counts = [], Counter()
    for hgnc_id, entries in sorted(clinical.items()):
        if hgnc_id not in mskcc:
            counts["no_mskcc_transcript"] += 1
            rows.append({"hgnc_id": hgnc_id, "gene_symbol": entries[0][1],
                         "mskcc_transcript": "", "clinical_transcript": entries[0][0],
                         "mskcc_aa_len": "", "clinical_aa_len": "", "aa_diff": "",
                         "verdict": "no_mskcc_transcript", "mskcc_explanation": ""})
            continue
        symbol, mskcc_tid, explanation = mskcc[hgnc_id]
        mskcc_seq = seqs.get(mskcc_tid, "")
        # A gene can list more than one clinical transcript (CDKN2A's two frames). Report the
        # best match, so a gene is not called different merely because of row order.
        best = None
        for clinical_tid, _ in entries:
            cseq = seqs.get(base_id(clinical_tid), "")
            v = verdict(mskcc_seq, cseq)
            rank = {"identical": 0, "same_length_differs": 1, "mskcc_longer": 2,
                    "mskcc_shorter": 3}.get(v, 4)
            if best is None or rank < best[0]:
                best = (rank, clinical_tid, cseq, v)
        _, clinical_tid, cseq, v = best
        counts[v] += 1
        rows.append({
            "hgnc_id": hgnc_id, "gene_symbol": symbol,
            "mskcc_transcript": mskcc_tid, "clinical_transcript": clinical_tid,
            "mskcc_aa_len": len(mskcc_seq) if mskcc_seq else "",
            "clinical_aa_len": len(cseq) if cseq else "",
            "aa_diff": (len(mskcc_seq) - len(cseq)) if (mskcc_seq and cseq) else "",
            "verdict": v, "mskcc_explanation": explanation,
        })

    with open(args.out, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    total = sum(counts.values())
    print(f"\n=== MSKCC vs clinical protein sequence ({args.build}) ===")
    for key in ("identical", "mskcc_longer", "mskcc_shorter", "same_length_differs",
                "missing_clinical_seq", "missing_mskcc_seq", "missing_both",
                "no_mskcc_transcript"):
        if counts[key]:
            pct = 100.0 * counts[key] / total
            print(f"  {key:<22} {counts[key]:>5}  ({pct:5.1f}%)")
    print(f"  {'TOTAL':<22} {total:>5}")
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
