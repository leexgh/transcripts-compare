#!/usr/bin/env python3
"""Define the gene universe: every gene reachable from a curated isoform list.

Genome Nexus covers all ~44.5k Ensembl genes, but it is a derived list (MSKCC isoform plus
an Ensembl-canonical fallback), so including its full span would inflate every later build
without adding a curated transcript to compare. The universe is therefore the union of the
genes that appear in a hand-maintained list:

  combined gene panels (final), MSKCC GRCh37 overrides, MSKCC GRCh38 overrides,
  lv7 DMP isoform overrides

MANE and Genome Nexus contribute transcripts for these genes but do not widen the universe.

Output: files/output/gene_universe.tsv, one row per gene with its identity and which
sources it came from.

Usage:
  python3 scripts/build_gene_universe.py
"""
from __future__ import annotations

import csv
import os
import sys
from collections import OrderedDict

csv.field_size_limit(10_000_000)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FILES = os.path.join(ROOT, "files")
OUT = os.path.join(FILES, "output", "gene_universe.tsv")

SOURCES = [
    ("combined_gene_panels",
     os.path.join(FILES, "isoform", "clinical", "output",
                  "combined_gene_panels_final.tsv")),
    ("mskcc_isoform_grch37",
     os.path.join(FILES, "harmonized", "isoform",
                  "isoform_overrides_at_mskcc_grch37.txt")),
    ("mskcc_isoform_grch38",
     os.path.join(FILES, "harmonized", "isoform",
                  "isoform_overrides_at_mskcc_grch38.txt")),
    ("lv7_dmp_isoform",
     os.path.join(FILES, "harmonized", "isoform", "clinical",
                  "dmp_isoform_merged_overrides.txt")),
]

IDENTITY = ["current_gene_symbol", "hgnc_id", "ensembl_gene_id", "entrez_gene_id"]


def main():
    genes = OrderedDict()
    for name, path in SOURCES:
        if not os.path.exists(path):
            sys.exit(f"missing {path}")
        with open(path, encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        seen = set()
        for row in rows:
            gene = (row.get("current_gene_symbol") or "").strip()
            if not gene:
                continue
            seen.add(gene)
            entry = genes.setdefault(gene, {c: "" for c in IDENTITY})
            entry["current_gene_symbol"] = gene
            for c in IDENTITY[1:]:
                # First non-empty value wins; all sources are harmonised to the same ids.
                if not entry[c]:
                    entry[c] = (row.get(c) or "").strip()
            entry.setdefault("sources", set()).add(name)
        print(f"  {name:<24} {len(seen)} genes")

    rows = []
    for gene, entry in genes.items():
        row = {c: entry[c] for c in IDENTITY}
        row["sources"] = ",".join(sorted(entry["sources"]))
        row["source_count"] = str(len(entry["sources"]))
        rows.append(row)
    rows.sort(key=lambda r: r["current_gene_symbol"])

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=IDENTITY + ["sources", "source_count"],
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    print(f"\n  universe: {len(rows)} genes -> {os.path.relpath(OUT, ROOT)}")
    missing_ensg = sum(1 for r in rows if not r["ensembl_gene_id"])
    missing_hgnc = sum(1 for r in rows if not r["hgnc_id"])
    print(f"  without ensembl_gene_id: {missing_ensg} | without hgnc_id: {missing_hgnc}")
    if missing_ensg:
        print("    " + ", ".join(r["current_gene_symbol"] for r in rows
                                 if not r["ensembl_gene_id"])[:400])


if __name__ == "__main__":
    main()
