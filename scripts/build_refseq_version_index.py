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

# Every RefSeq release present is scanned, not just the newest per assembly. An isoform
# list may name a version that only an older release carried: GRM1's NM_000838.3,
# SETD1B's NM_015048.1 and TET3's NM_144993.1 exist only in the GRCh37 top_level files,
# and EP400's NM_015409.4 only in p12 and the top_level files. Treating those as retired
# because the newest GFF lacks them is wrong -- they are superseded, not withdrawn.
SOURCES = {
    "GRCh37": [
        ("GCF_000001405.25_GRCh37.p13_genomic.gff", "GRCh37.p13"),
        ("ref_GRCh37.p13_top_level.gff3", "GRCh37.p13 top_level"),
        ("ref_GRCh37.p10_top_level.gff3", "GRCh37.p10 top_level"),
    ],
    "GRCh38": [
        ("GCF_000001405.40_GRCh38.p14_genomic.gff", "GRCh38.p14"),
        ("GCF_000001405.38_GRCh38.p12_genomic.gff", "GRCh38.p12"),
    ],
}
OUT_NAMES = {"GRCh37": "refseq_versions_grch37.tsv",
             "GRCh38": "refseq_versions_grch38.tsv"}

TRANSCRIPT_FEATURES = {"mRNA", "transcript", "ncRNA", "rRNA", "tRNA", "primary_transcript",
                       "lnc_RNA", "snRNA", "snoRNA", "miRNA", "antisense_RNA",
                       "V_gene_segment", "C_gene_segment", "D_gene_segment",
                       "J_gene_segment"}
ID_RE = re.compile(r"transcript_id=([A-Za-z_0-9.]+)")


def scan(path, versions=None):
    versions = defaultdict(set) if versions is None else versions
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
    for build, releases in SOURCES.items():
        versions = defaultdict(set)
        provenance = defaultdict(set)
        for name, label in releases:
            gff = os.path.join(FILES, "input", name)
            if not os.path.exists(gff):
                print(f"  [skip] missing {name}", file=sys.stderr)
                continue
            print(f"scanning {label}: {name} …", flush=True)
            before = {b: set(v) for b, v in versions.items()}
            scan(gff, versions)
            added = sum(len(v - before.get(b, set())) for b, v in versions.items())
            for base, vs in versions.items():
                for v in vs - before.get(base, set()):
                    provenance[(base, v)].add(label)
            print(f"    +{added} transcript versions")

        os.makedirs(OUT, exist_ok=True)
        path = os.path.join(OUT, OUT_NAMES[build])
        with open(path, "w", encoding="utf-8") as fh:
            fh.write("base_id\tversions\tlatest\treleases\n")
            for base in sorted(versions):
                vs = sorted(versions[base])
                rel = ";".join(
                    f"{v}:{'/'.join(sorted(provenance[(base, v)]))}" for v in vs)
                fh.write(f"{base}\t{','.join(str(v) for v in vs)}\t{vs[-1]}\t{rel}\n")
        multi = sum(1 for v in versions.values() if len(v) > 1)
        print(f"  {build}: {len(versions)} accessions, {multi} with more than one "
              f"version across releases -> {os.path.relpath(path, ROOT)}\n")


if __name__ == "__main__":
    main()
