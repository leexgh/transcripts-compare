#!/usr/bin/env python3
"""Fetch RefSeq transcript versions that no local release carries, straight from NCBI.

The GFF releases on disk only hold the versions current at each release. An isoform list
can name an older one: APC's NM_000038.4 and EP400's NM_015409.3 appear in no release here.
Substituting the nearest available version is a guess, and sometimes a wrong one -- EP400's
NM_015409.5 is 3,123 aa against .3's 3,122, so the substitution silently moved every
residue after the difference.

This fetches the exact record from NCBI, caches the GenBank file, and writes a supplement
table that the protein index loads as a backfill. Only accessions that are genuinely
missing locally are fetched, so a normal run makes no network calls.

Output:
  files/annotations/refseq_archive/<accession>.gb   cached GenBank records
  files/annotations/refseq_archive/archived_refseq_proteins.tsv

Usage:
  python3 scripts/fetch_archived_refseq.py                  # fetch what is missing
  python3 scripts/fetch_archived_refseq.py NM_000038.4 ...  # fetch specific accessions
"""
from __future__ import annotations

import csv
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

csv.field_size_limit(10_000_000)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FILES = os.path.join(ROOT, "files")
OUT_DIR = os.path.join(FILES, "output")
ARCHIVE = os.path.join(FILES, "annotations", "refseq_archive")
TABLE = os.path.join(ARCHIVE, "archived_refseq_proteins.tsv")
PANEL = os.path.join(FILES, "isoform", "clinical", "output",
                     "combined_gene_panels_final.tsv")

EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
DELAY = 0.4          # NCBI asks for no more than 3 requests a second
RETRIES = 3

TRANSLATION_RE = re.compile(r'/translation="([^"]+)"', re.S)
GENE_RE = re.compile(r'/gene="([^"]+)"')
VERSION_RE = re.compile(r"^VERSION\s+(\S+)", re.M)
ID_RE = re.compile(r"^[NX][MR]_\d+\.\d+$")


def read_tsv(path):
    if not os.path.exists(path):
        return []
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def local_versions():
    """Every accession.version the local releases and protein tables know about."""
    known = set()
    for name in ("refseq_versions_grch37.tsv", "refseq_versions_grch38.tsv"):
        path = os.path.join(OUT_DIR, name)
        if not os.path.exists(path):
            continue
        with open(path, encoding="utf-8") as fh:
            next(fh, None)
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                for v in parts[1].split(","):
                    if v:
                        known.add(f"{parts[0]}.{v}")
    for name in ("refseq_transcripts_grch37.tsv", "refseq_transcripts_grch38.tsv"):
        for row in read_tsv(os.path.join(OUT_DIR, name)):
            known.add(row["refseq_transcript_id"])
    return known


def referenced_versions():
    """Versioned RefSeq ids named by the isoform lists."""
    wanted = set()
    for row in read_tsv(PANEL):
        for column, value in row.items():
            if not column.endswith("_refseq"):
                continue
            token = (value or "").strip().rstrip("*!")
            if ID_RE.match(token):
                wanted.add(token)
    for name in ("isoform_overrides_at_mskcc_grch37.txt",
                 "isoform_overrides_at_mskcc_grch38.txt"):
        for row in read_tsv(os.path.join(FILES, "harmonized", "isoform", name)):
            token = (row.get("refseq_id") or "").strip()
            if ID_RE.match(token):
                wanted.add(token)
    return wanted


def fetch(accession):
    path = os.path.join(ARCHIVE, f"{accession}.gb")
    if os.path.exists(path) and os.path.getsize(path) > 0:
        return open(path, encoding="utf-8").read()
    url = (f"{EFETCH}?db=nuccore&id={urllib.parse.quote(accession)}"
           f"&rettype=gb&retmode=text")
    for attempt in range(RETRIES):
        try:
            with urllib.request.urlopen(url, timeout=60) as fh:
                text = fh.read().decode("utf-8", "replace")
            time.sleep(DELAY)
            if "VERSION" not in text:
                return ""
            os.makedirs(ARCHIVE, exist_ok=True)
            with open(path, "w", encoding="utf-8") as out:
                out.write(text)
            return text
        except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError) as exc:
            if attempt == RETRIES - 1:
                print(f"  [WARN] {accession}: {exc}", file=sys.stderr)
            time.sleep(2 ** attempt)
    return ""


def parse(text):
    version = VERSION_RE.search(text)
    translation = TRANSLATION_RE.search(text)
    gene = GENE_RE.search(text)
    return (version.group(1) if version else "",
            re.sub(r"\s+", "", translation.group(1)) if translation else "",
            gene.group(1) if gene else "")


def main():
    explicit = [a for a in sys.argv[1:] if ID_RE.match(a)]
    known = local_versions()
    if explicit:
        missing = sorted(set(explicit))
    else:
        missing = sorted(referenced_versions() - known)
    print(f"locally known accession.versions: {len(known)}")
    print(f"named by an isoform list but absent locally: {len(missing)}")
    if not missing:
        print("nothing to fetch")
        return

    rows = []
    for accession in missing:
        text = fetch(accession)
        if not text:
            print(f"  {accession}: not retrievable")
            continue
        version, protein, gene = parse(text)
        print(f"  {accession}: {gene or '?'} {len(protein)} aa"
              + ("" if version == accession else f"  [NCBI returned {version}]"))
        if protein:
            rows.append({"refseq_transcript_id": accession, "gene_symbol": gene,
                         "protein_sequence": protein})

    if rows:
        os.makedirs(ARCHIVE, exist_ok=True)
        with open(TABLE, "w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(
                fh, fieldnames=["refseq_transcript_id", "gene_symbol",
                                "protein_sequence"],
                delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        print(f"\nwrote {os.path.relpath(TABLE, ROOT)} ({len(rows)} transcripts)")


if __name__ == "__main__":
    main()
