#!/usr/bin/env python3
"""Pre-step 3: merge the three germline intronic variant sheets into one file.

all.csv is a strict superset of the other two: every variant in deep_intronic.csv and in
only_sinai_entry_in_clinvar.csv also appears in it. So the merge is not really a union --
it is all.csv plus two provenance flags recording which sub-sheet each variant came from,
which is the part that would otherwise be lost.

The three sheets spell the same columns differently ("CVRg transcripts" vs "Transcripts in
CVRg", "Clinvar (ID)" vs "Clinvar (ID) " with a trailing space), so headers are normalised
to snake_case first.

Variants are keyed on gene + position + ref/alt + ClinVar id. The ClinVar id is
load-bearing: 243 of the 291 rows carry no ref/alt at all (promoter and deep intronic
variants described only in cDNA terms), and without it those would collapse into each
other despite being distinct variants. The cDNA string cannot serve as the key instead
because the three sheets spell it differently for the same variant --
"NM_000038.6:c.532-941G>A" in one and "NM_000038.6(APC):c.532-941G>A" in another.

These variants are GRCh37 only.

Usage:
  python3 scripts/merge_germline_intronic.py
"""
from __future__ import annotations

import csv
import os
import sys
from collections import OrderedDict, defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FILES = os.path.join(ROOT, "files")
SRC = os.path.join(FILES, "harmonized", "annotations", "germline_intronic_variants")
OUT = os.path.join(FILES, "annotations", "germline_intronic_variants", "output")

JOIN = " | "
ASSEMBLY = "GRCh37"

SOURCES = [
    ("all.csv", "in_all"),
    ("deep_intronic.csv", "in_deep_intronic"),
    ("only_sinai_entry_in_clinvar.csv", "in_only_sinai_entry_in_clinvar"),
]

# Varying spellings in the three sheets -> one normalised column name.
COLUMN_MAP = {
    "cvrg transcripts": "cvrg_transcripts",
    "transcripts in cvrg": "cvrg_transcripts",
    "gene": "gene_as_recorded",
    "cdna": "cdna",
    "chromosome": "chromosome",
    "start genomic position": "start_position",
    "end genomic position": "end_position",
    "ref": "ref",
    "alt": "alt",
    "comments": "comments",
    "clinvar (id)": "clinvar_id",
    "germline classification( in clivnar)": "clinvar_germline_classification",
    "germline classification (in clinvar)": "clinvar_germline_classification",
    "current_gene_symbol": "current_gene_symbol",
    "hgnc_id": "hgnc_id",
    "ensembl_gene_id": "ensembl_gene_id",
    "entrez_gene_id": "entrez_gene_id",
}

IDENTITY = ["current_gene_symbol", "hgnc_id", "ensembl_gene_id", "entrez_gene_id"]
DATA_COLS = ["gene_as_recorded", "cvrg_transcripts", "cdna", "chromosome",
             "start_position", "end_position", "ref", "alt",
             "clinvar_id", "clinvar_germline_classification", "comments"]
KEY_COLS = ["hgnc_id", "chromosome", "start_position", "end_position", "ref", "alt",
            "clinvar_id"]


def normalise(row):
    out = {}
    for raw, value in row.items():
        if raw is None:
            continue
        name = COLUMN_MAP.get(raw.strip().lower())
        # The sheets end with a trailing comma, producing one unnamed empty column.
        if name:
            out[name] = (value or "").strip()
    return out


def read(name):
    path = os.path.join(SRC, name)
    with open(path, encoding="utf-8") as fh:
        return [normalise(r) for r in csv.DictReader(fh)]


def merge(values):
    """Distinct non-empty values in first-seen order."""
    return JOIN.join(OrderedDict.fromkeys(v for v in values if v))


def main():
    if not os.path.isdir(SRC):
        sys.exit(f"missing {SRC}; run scripts/harmonize_symbols.py first")

    flags = [flag for _, flag in SOURCES]
    merged = OrderedDict()
    for name, flag in SOURCES:
        rows = read(name)
        print(f"  {name}: {len(rows)} rows")
        for row in rows:
            key = tuple(row.get(c, "") for c in KEY_COLS)
            entry = merged.setdefault(key, {"rows": [], "flags": set()})
            entry["rows"].append(row)
            entry["flags"].add(flag)

    header = IDENTITY + ["assembly"] + DATA_COLS + flags + ["source_sheet_count"]
    out_rows = []
    for entry in merged.values():
        rows = entry["rows"]
        row = {c: rows[0].get(c, "") for c in IDENTITY}
        row["assembly"] = ASSEMBLY
        for c in DATA_COLS:
            row[c] = merge([r.get(c, "") for r in rows])
        for flag in flags:
            row[flag] = "TRUE" if flag in entry["flags"] else "FALSE"
        row["source_sheet_count"] = str(len(entry["flags"]))
        out_rows.append(row)

    # Sort by genomic position, with non-numeric chromosomes last.
    def sort_key(r):
        chrom = r["chromosome"]
        return (0, int(chrom)) if chrom.isdigit() else (1, 0), chrom, \
            int(r["start_position"] or 0)
    out_rows.sort(key=lambda r: (sort_key(r), r["current_gene_symbol"]))

    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, "germline_intronic_variants_merged.tsv")
    with open(path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=header, delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(out_rows)

    print(f"\n  wrote {os.path.relpath(path, ROOT)} ({len(out_rows)} variants)")
    combos = defaultdict(int)
    for r in out_rows:
        combos[tuple(f for f in flags if r[f] == "TRUE")] += 1
    for combo, n in sorted(combos.items(), key=lambda kv: -kv[1]):
        print(f"    {n:>4}  {' + '.join(c.replace('in_', '') for c in combo)}")
    genes = {r["current_gene_symbol"] for r in out_rows}
    print(f"  {len(genes)} distinct genes")
    no_alleles = sum(1 for r in out_rows if not r["ref"] and not r["alt"])
    if no_alleles:
        print(f"  {no_alleles} variants carry no ref/alt and are identified by "
              f"position + ClinVar id")
    no_clinvar = sum(1 for r in out_rows if r["clinvar_id"] in ("", "NA"))
    if no_clinvar:
        print(f"  {no_clinvar} variants have no ClinVar id")


if __name__ == "__main__":
    main()
