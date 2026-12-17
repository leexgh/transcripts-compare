#!/usr/bin/env python3
"""Recover Ensembl proteins for universe genes the prebuilt tables skipped.

`ensembl_transcripts_{grch37,grch38}.tsv` are emitted by pipeline/build_gene_set.py,
which walks a 19k-gene `gene_set.tsv`. The transcript-visualiser universe is assembled
from the isoform lists afterwards, so a gene that entered through one of those lists but
is absent from `gene_set.tsv` gets no row at all -- and then every annotation on it is
reported as "lost" when the truth is "not evaluable".

AKR7L is the case: ENSG00000211454 is a polymorphic pseudogene on GRCh37 and
protein_coding_LoF on GRCh38, so it never made the gene set, yet two isoform lists name
its transcripts and cancer hotspots sit on them. Both proteins are already in the Ensembl
pep FASTA on disk -- nothing needs downloading, the tables simply never looked.

Appends the missing rows in place. Rerunning is a no-op.

Usage:
  python3 scripts/backfill_ensembl_proteins.py
  python3 scripts/backfill_ensembl_proteins.py --dry-run
"""
from __future__ import annotations

import argparse
import csv
import os
import re
import sys
from collections import defaultdict

csv.field_size_limit(10_000_000)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FILES = os.path.join(ROOT, "files")
OUT_DIR = os.path.join(FILES, "output")
UNIVERSE = os.path.join(OUT_DIR, "gene_universe.tsv")

SOURCES = {
    "GRCh37": ("ensembl_transcripts_grch37.tsv", "Homo_sapiens.GRCh37.87.gtf",
               "Homo_sapiens.GRCh37.pep.all.fa"),
    "GRCh38": ("ensembl_transcripts_grch38.tsv", "Homo_sapiens.GRCh38.111.gtf",
               "Homo_sapiens.GRCh38.pep.all.fa"),
}
HEADER = ["gene_symbol", "entrez_id", "hgnc_id", "ensembl_gene_id",
          "ensembl_transcript_id", "ensembl_protein_id", "protein_sequence"]
ATTR = re.compile(r'(\w+) "([^"]+)"')


def versioned(attrs, base_key, version_key):
    base = attrs.get(base_key, "")
    version = attrs.get(version_key, "")
    return f"{base}.{version}" if base and version else base


def scan_gtf(path, wanted_genes):
    """{ensg -> {(enst.version, ensp.version)}} from the CDS lines of wanted genes."""
    found = defaultdict(set)
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.split("\t", 9)
            if len(f) < 9 or f[2] != "CDS":
                continue
            attrs = dict(ATTR.findall(f[8]))
            gene = attrs.get("gene_id", "")
            if gene not in wanted_genes:
                continue
            enst = versioned(attrs, "transcript_id", "transcript_version")
            ensp = versioned(attrs, "protein_id", "protein_version")
            if enst and ensp:
                found[gene].add((enst, ensp))
    return found


def scan_pep(path, wanted_proteins):
    """{ensp.version -> sequence} for the proteins asked for."""
    out, keep, chunks = {}, None, []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if keep:
                    out[keep] = "".join(chunks)
                ident = line[1:].split(None, 1)[0]
                keep = ident if ident in wanted_proteins else None
                chunks = []
            elif keep:
                chunks.append(line.strip())
    if keep:
        out[keep] = "".join(chunks)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dry-run", action="store_true", help="report, write nothing")
    args = ap.parse_args()

    if not os.path.exists(UNIVERSE):
        sys.exit(f"missing {UNIVERSE}; run scripts/build_gene_universe.py first")
    with open(UNIVERSE, encoding="utf-8") as fh:
        universe = [r for r in csv.DictReader(fh, delimiter="\t") if r["ensembl_gene_id"]]
    by_ensg = {r["ensembl_gene_id"]: r for r in universe}
    print(f"universe genes with an Ensembl id: {len(by_ensg)}")

    for assembly, (table_name, gtf_name, pep_name) in SOURCES.items():
        table = os.path.join(OUT_DIR, table_name)
        gtf = os.path.join(FILES, "input", gtf_name)
        pep = os.path.join(FILES, "input", pep_name)
        if not all(os.path.exists(p) for p in (table, gtf, pep)):
            print(f"  [skip] {assembly}: missing an input", file=sys.stderr)
            continue
        with open(table, encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        have = {r["ensembl_transcript_id"] for r in rows}
        covered = {r["ensembl_gene_id"] for r in rows}

        gaps = {g for g in by_ensg if g not in covered}
        print(f"\n{assembly}: {len(rows)} rows, {len(covered)} genes; "
              f"{len(gaps)} universe gene(s) absent from the table")
        if not gaps:
            continue
        found = scan_gtf(gtf, gaps)
        wanted_proteins = {ensp for pairs in found.values() for _, ensp in pairs}
        seqs = scan_pep(pep, wanted_proteins) if wanted_proteins else {}

        added = []
        for ensg, pairs in sorted(found.items()):
            gene = by_ensg[ensg]
            for enst, ensp in sorted(pairs):
                if enst in have:
                    continue
                sequence = seqs.get(ensp, "")
                if not sequence:
                    print(f"    [note] {gene['current_gene_symbol']} {enst}: "
                          f"{ensp} has no sequence in the pep FASTA")
                    continue
                added.append({
                    "gene_symbol": gene["current_gene_symbol"],
                    "entrez_id": gene["entrez_gene_id"],
                    "hgnc_id": gene["hgnc_id"],
                    "ensembl_gene_id": ensg,
                    "ensembl_transcript_id": enst,
                    "ensembl_protein_id": ensp,
                    "protein_sequence": sequence,
                })
        for r in added:
            print(f"    + {r['gene_symbol']:<12}{r['ensembl_transcript_id']:<22}"
                  f"{r['ensembl_protein_id']:<22}{len(r['protein_sequence'])} aa")
        no_coding = sorted(by_ensg[g]["current_gene_symbol"] for g in gaps if g not in found)
        if no_coding:
            print(f"    {len(no_coding)} gap gene(s) have no CDS in this release "
                  f"(nothing to recover): {', '.join(no_coding[:12])}")
        if added and not args.dry_run:
            with open(table, "a", encoding="utf-8", newline="") as fh:
                csv.DictWriter(fh, fieldnames=HEADER, delimiter="\t",
                               lineterminator="\n", extrasaction="ignore").writerows(added)
            print(f"    appended {len(added)} row(s) to {os.path.relpath(table, ROOT)}")
        elif added:
            print(f"    (dry run: would append {len(added)} row(s))")


if __name__ == "__main__":
    main()
