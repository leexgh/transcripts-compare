#!/usr/bin/env python3
"""Extract the RefSeq transcript versions present in each assembly's RefSeq GFF.

Ensembl ids already have a version lookup shipped with the GTFs
(files/input/*.gtf.version_map, a pickled {bare ENST: version} dict). RefSeq has no
equivalent, so this builds one by scanning the genomic GFFs once.

The index is what decides between competing versions when an isoform list carries a bare
RefSeq id: of the versions seen across the other lists, usually only one actually exists
in the assembly, which resolves the ambiguity without guessing.

Output (TSV, one row per transcript):  base_id, versions, latest
where `versions` is every version found, comma separated and ascending.

Usage:
  python3 scripts/build_refseq_version_index.py
"""
from __future__ import annotations

import os
import re
import sys
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FILES = os.path.join(ROOT, "files")
OUT = os.path.join(FILES, "output")

SOURCES = [
    ("GRCh37", "GCF_000001405.25_GRCh37.p13_genomic.gff", "refseq_versions_grch37.tsv"),
    ("GRCh38", "GCF_000001405.40_GRCh38.p14_genomic.gff", "refseq_versions_grch38.tsv"),
]

TRANSCRIPT_FEATURES = {"mRNA", "transcript", "ncRNA", "rRNA", "tRNA", "primary_transcript",
                       "lnc_RNA", "snRNA", "snoRNA", "miRNA", "antisense_RNA",
                       "V_gene_segment", "C_gene_segment", "D_gene_segment",
                       "J_gene_segment"}
ID_RE = re.compile(r"transcript_id=([A-Za-z_0-9.]+)")


def scan(path):
    versions = defaultdict(set)
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            fields = line.split("\t", 9)
            if len(fields) < 9 or fields[2] not in TRANSCRIPT_FEATURES:
                continue
            m = ID_RE.search(fields[8])
            if not m:
                continue
            tid = m.group(1)
            base, _, ver = tid.partition(".")
            if ver.isdigit():
                versions[base].add(int(ver))
    return versions


def main():
    for build, gff_name, out_name in SOURCES:
        gff = os.path.join(FILES, "input", gff_name)
        if not os.path.exists(gff):
            print(f"[ERROR] missing {gff}", file=sys.stderr)
            continue
        print(f"scanning {gff_name} …", flush=True)
        versions = scan(gff)
        os.makedirs(OUT, exist_ok=True)
        path = os.path.join(OUT, out_name)
        with open(path, "w", encoding="utf-8") as fh:
            fh.write("base_id\tversions\tlatest\n")
            for base in sorted(versions):
                vs = sorted(versions[base])
                fh.write(f"{base}\t{','.join(str(v) for v in vs)}\t{vs[-1]}\n")
        multi = sum(1 for v in versions.values() if len(v) > 1)
        print(f"  {build}: {len(versions)} transcripts "
              f"({multi} with more than one version in the file) "
              f"-> {os.path.relpath(path, ROOT)}")


if __name__ == "__main__":
    main()
