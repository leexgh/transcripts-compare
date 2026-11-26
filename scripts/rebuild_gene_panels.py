#!/usr/bin/env python3
"""Pre-step 6: rebuild the combined gene panel file as a transcript-per-cell table.

combined_gene_panels_3.txt is confirmed the most complete of the three generations: every
column and every gene of combined_gene_panels.txt is contained in _2, and all of _2 is
contained in _3, which adds four ACCESS-Heme-variant columns and 13 genes. Exactly one cell
changed between _2 and _3 (HIST1H2AC's Alternate_Gene), which is the manual fix in
combine_gene_panels_new_access_heme.R. So _3 is the input here.

What changes relative to _3:
  * boolean membership columns are dropped -- a panel with no transcript is not an isoform
    list and cannot be compared, so it has nothing to contribute to the visualiser
  * each remaining source becomes one or two columns (RefSeq, Ensembl, or both)
  * Isoform_override, a bare boolean in _3, becomes two real transcript columns filled from
    dmp_isoform_merged_overrides.txt, renamed lv7_dmp_isoform
  * absent genes are NA rather than FALSE
  * bare ids are completed where a version can be established, and marked -- see lib_ids

Also reconstructs the two FORTE inputs that combine_genes.R reads from paths outside this
repo (clinical_genes.txt and clinical_allowlist_hg19.txt). Only the clinical subset of the
hg19 allowlist ever reaches the output, and that subset is recoverable from _3's own FORTE
columns, so the reconstruction is faithful to what the pipeline consumes. It is however
circular -- derived from the file it would help rebuild -- so it cannot independently
validate _3; the lineage check above is what does that.

Usage:
  python3 scripts/rebuild_gene_panels.py
"""
from __future__ import annotations

import csv
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_ids import VersionResolver, clean, split_id, is_ensembl  # noqa: E402

csv.field_size_limit(10_000_000)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FILES = os.path.join(ROOT, "files")
PANEL = os.path.join(FILES, "harmonized", "isoform", "clinical",
                     "combined_gene_panels_3.txt")
DMP = os.path.join(FILES, "harmonized", "isoform", "clinical",
                   "dmp_isoform_merged_overrides.txt")
OUT = os.path.join(FILES, "isoform", "clinical", "output")
RECONSTRUCTED = os.path.join(FILES, "isoform", "clinical", "reconstructed")

NA = "NA"
IDENTITY = ["current_gene_symbol", "hgnc_id", "ensembl_gene_id", "entrez_gene_id"]

# Typos in the source lists, corrected explicitly rather than silently. NM accessions are
# six digits, so NM_00800 cannot exist; FGF1's real transcript is NM_000800, which is
# present in both assemblies at version 5. Corrections stay visible in the output because
# the value still goes through version resolution and keeps its marker.
ID_TYPO_FIXES = {
    "NM_00800": "NM_000800",
}

# Accessions that parse correctly and are real, but no longer exist in the current RefSeq
# annotation of either assembly. These are left bare rather than guessed at, because a
# retired clinical transcript is a finding the visualiser should surface, not paper over.
KNOWN_RETIRED = {
    "NM_000838": "GRM1",
    "NM_015048": "SETD1B",
    "NM_144993": "TET3",
    "ENST00000376117": "LTB",
}

# (output column, source column in _3, assembly, id type). Order defines output order.
TRANSCRIPT_COLUMNS = [
    ("clinical_refseq", "Clinical_RefSeq_Transcript", "GRCh37", "refseq"),
    ("lv7_dmp_isoform_ensembl", None, "GRCh37", "ensembl"),
    ("lv7_dmp_isoform_refseq", None, "GRCh37", "refseq"),
    ("access_heme_refseq", "ACCESS_Heme_RefSeq", "GRCh37", "refseq"),
    ("access_heme_ensembl", "ACCESS_Heme_Ensembl", "GRCh37", "ensembl"),
    ("access_heme_v1_variants_refseq", "Access_Heme_V1_Variants_Transcript",
     "GRCh37", "refseq"),
    ("access_heme_v2_variants_refseq", "Access_Heme_V2_Variants_Transcript",
     "GRCh37", "refseq"),
    ("access_v2_refseq", "ACCESS_v2_RefSeq", "GRCh37", "refseq"),
    ("msk_access_refseq", "MSK_ACCESS_RefSeq", "GRCh37", "refseq"),
    ("germline_outside_protein_refseq", "Germline_Outside_Protein_RefSeq",
     "GRCh37", "refseq"),
    ("forte_h19_refseq", "FORTE_h19_RefSeq", "GRCh37", "refseq"),
    ("forte_h19_ensembl", "FORTE_h19_Ensembl", "GRCh37", "ensembl"),
    ("forte_h38_refseq", "FORTE_h38_RefSeq", "GRCh38", "refseq"),
    ("forte_h38_ensembl", "FORTE_h38_Ensembl", "GRCh38", "ensembl"),
]
# The clinical transcript is the production choice, so its version wins a tie.
CLINICAL_COLUMNS = {"Clinical_RefSeq_Transcript", "dmp_refseq_id", "refseq_id"}
SOURCE_COLUMNS = [src for _, src, _, _ in TRANSCRIPT_COLUMNS if src]

# Versions are borrowed from every isoform list of the same assembly, not just from the
# other columns of this file -- those lists are where most of the recorded versions live
# (the MSKCC GRCh37 overrides alone carry 521 fully versioned RefSeq ids).
# Deliberately NOT pooled across assemblies: a RefSeq accession version is in principle
# assembly independent, so borrowing GRCh38 versions for GRCh37 ids would resolve more
# cells, but it would also assert a version that the GRCh37 annotation may never have
# carried. Kept separate by request; revisit if the '!' count matters.
BORROW_SOURCES = [
    ("GRCh37", os.path.join(FILES, "harmonized", "isoform",
                            "isoform_overrides_at_mskcc_grch37.txt"),
     ["refseq_id", "enst_id"]),
    ("GRCh38", os.path.join(FILES, "harmonized", "isoform",
                            "isoform_overrides_at_mskcc_grch38.txt"),
     ["refseq_id", "enst_id"]),
    ("GRCh38", os.path.join(FILES, "harmonized", "isoform",
                            "MANE.GRCh38.v1.2.summary.txt"),
     ["RefSeq_nuc", "Ensembl_nuc"]),
    ("GRCh37", os.path.join(FILES, "annotations", "oncokb", "output",
                            "oncokb_genes_merged.tsv"),
     ["GRCh37 RefSeq", "GRCh37 Isoform"]),
    ("GRCh38", os.path.join(FILES, "annotations", "oncokb", "output",
                            "oncokb_genes_merged.tsv"),
     ["GRCh38 RefSeq", "GRCh38 Isoform"]),
]


def read_tsv(path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, header, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=header, delimiter="\t",
                               lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    print(f"  wrote {os.path.relpath(path, ROOT)} ({len(rows)} rows)")


def reconstruct_forte_assets(panel):
    """Recreate the two FORTE inputs that live outside this repo."""
    clinical_genes = [r for r in panel if r.get("FORTE") == "TRUE"]
    write_tsv(os.path.join(RECONSTRUCTED, "clinical_genes.txt"),
              ["gene_name"],
              [{"gene_name": r["current_gene_symbol"]} for r in clinical_genes])

    allowlist = []
    for r in clinical_genes:
        enst, refseq = clean(r.get("FORTE_h19_Ensembl")), clean(r.get("FORTE_h19_RefSeq"))
        if enst or refseq:
            allowlist.append({"gene_name": r["current_gene_symbol"],
                              "ensembl_transcript": enst, "refseq_transcript": refseq})
    write_tsv(os.path.join(RECONSTRUCTED, "clinical_allowlist_hg19.txt"),
              ["gene_name", "ensembl_transcript", "refseq_transcript"], allowlist)
    print(f"    reconstructed from _3's FORTE columns: {len(clinical_genes)} clinical "
          f"genes, {len(allowlist)} hg19 allowlist rows")


def check_id_types(panel):
    """Confirm each source column holds the id type the mapping claims."""
    problems = []
    for out_col, src, assembly, id_type in TRANSCRIPT_COLUMNS:
        if not src:
            continue
        wrong = set()
        for row in panel:
            base, _ = split_id(clean(row.get(src)))
            if not base:
                continue
            actual = "ensembl" if is_ensembl(base) else "refseq"
            if actual != id_type:
                wrong.add(base)
        if wrong:
            problems.append((src, id_type, sorted(wrong)[:5], len(wrong)))
    for src, expected, sample, n in problems:
        # Not an error. combine_genes.R copies the DMP isoform override (an ENST) into
        # Clinical_RefSeq_Transcript for a handful of genes, so a few Ensembl ids sit in
        # RefSeq-named columns. The value is kept as recorded and resolved by its real id
        # type; consumers should route on the id prefix, not the column name.
        print(f"  [note] {src}: {n} value(s) are {('ensembl' if expected == 'refseq' else 'refseq')}, "
              f"not {expected} -> {sample}")
    return not problems


def main():
    for path in (PANEL, DMP):
        if not os.path.exists(path):
            sys.exit(f"missing {path}; run scripts/harmonize_symbols.py first")

    panel = read_tsv(PANEL)
    dmp = read_tsv(DMP)
    print(f"[1/4] inputs: {len(panel)} panel rows, {len(dmp)} dmp isoform rows")

    print("\n[2/4] reconstructing FORTE assets")
    reconstruct_forte_assets(panel)

    print("\n[3/4] checking id types per column")
    if check_id_types(panel):
        print("  all columns hold the expected id type")

    # DMP isoform transcripts, keyed on the harmonised gene so the CDKN2A frames land
    # on the right rows.
    # Despite its name, #isoform_override holds a RefSeq id for 510 of 514 rows and an
    # Ensembl id for only 4, so the two columns are routed by what each value actually is
    # rather than by column name. #isoform_override wins for RefSeq because it is the one
    # that carries a version.
    dmp_by_gene = {}
    for row in dmp:
        gene = row["current_gene_symbol"]
        enst = refseq = ""
        for value in (clean(row.get("#isoform_override")), clean(row.get("dmp_refseq_id"))):
            base, _ = split_id(value)
            if not base:
                continue
            if is_ensembl(base):
                enst = enst or value
            else:
                refseq = refseq or value
        dmp_by_gene[gene] = (enst, refseq)

    resolver = VersionResolver()
    for assembly in ("GRCh37", "GRCh38"):
        cols = [src for _, src, a, _ in TRANSCRIPT_COLUMNS if src and a == assembly]
        resolver.register_all(panel, cols, assembly, CLINICAL_COLUMNS)
    resolver.register_all(dmp, ["dmp_refseq_id"], "GRCh37", CLINICAL_COLUMNS)
    for assembly, path, columns in BORROW_SOURCES:
        if not os.path.exists(path):
            print(f"  [WARN] borrow source missing: {os.path.relpath(path, ROOT)}",
                  file=sys.stderr)
            continue
        resolver.register_all(read_tsv(path), columns, assembly, CLINICAL_COLUMNS)

    out_header = (IDENTITY + ["gene_as_recorded", "alternate_gene"]
                  + [c for c, _, _, _ in TRANSCRIPT_COLUMNS])
    out_rows, filled, typos = [], defaultdict(int), []
    for row in panel:
        gene = row["current_gene_symbol"]
        out = {c: row.get(c, "") for c in IDENTITY}
        out["gene_as_recorded"] = row.get("Gene", "")
        out["alternate_gene"] = clean(row.get("Alternate_Gene")) or NA

        dmp_enst, dmp_refseq = dmp_by_gene.get(gene, ("", ""))
        for out_col, src, assembly, _ in TRANSCRIPT_COLUMNS:
            if out_col == "lv7_dmp_isoform_ensembl":
                raw = dmp_enst
            elif out_col == "lv7_dmp_isoform_refseq":
                raw = dmp_refseq
            else:
                raw = clean(row.get(src))
            base, version = split_id(raw)
            if not base:
                out[out_col] = NA
                continue
            if base in ID_TYPO_FIXES:
                fixed = ID_TYPO_FIXES[base]
                typos.append((gene, out_col, base, fixed))
                raw = f"{fixed}.{version}" if version is not None else fixed
            out[out_col] = resolver.resolve_marked(raw, assembly)
            filled[out_col] += 1
        out_rows.append(out)

    out_rows.sort(key=lambda r: r["current_gene_symbol"])
    print("\n[4/4] writing output")
    write_tsv(os.path.join(OUT, "combined_gene_panels_final.tsv"), out_header, out_rows)

    print("\n  transcripts present per column:")
    for out_col, _, assembly, id_type in TRANSCRIPT_COLUMNS:
        marked = sum(1 for r in out_rows if r[out_col].endswith(("*", "!")))
        print(f"    {out_col:<34} {assembly}  {filled[out_col]:>4} "
              f"({marked} version-completed)")
    print("\n  version resolution:")
    resolver.report("    ")
    if typos:
        print(f"\n  corrected {len(typos)} malformed id(s):")
        for gene, col, was, now in typos:
            print(f"      {gene:<14} {col:<32} {was} -> {now}")
    retired = [(r["current_gene_symbol"], c, r[c])
               for r in out_rows for c, _, _, _ in TRANSCRIPT_COLUMNS
               if r[c] != NA and "." not in r[c]]
    if retired:
        print(f"\n  [retired/unknown] {len(retired)} id(s) left bare -- not present in "
              f"the current annotation of their assembly:")
        for gene, col, value in retired:
            note = "retired" if value in KNOWN_RETIRED else "not in this assembly"
            print(f"      {gene:<14} {col:<32} {value:<18} ({note})")
    guessed = [(r["current_gene_symbol"], c, r[c])
               for r in out_rows for c, _, _, _ in TRANSCRIPT_COLUMNS
               if r[c].endswith("!")]
    if guessed:
        print(f"\n  [!] {len(guessed)} cells use the newest reference version because no "
              f"candidate existed (marked '!'):")
        for gene, col, value in guessed[:15]:
            print(f"      {gene:<14} {col:<32} {value}")
        if len(guessed) > 15:
            print(f"      ... and {len(guessed) - 15} more")


if __name__ == "__main__":
    main()
