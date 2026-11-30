#!/usr/bin/env python3
"""Find transcript ids that no longer exist, and propose a successor with a stated reason.

Every isoform list and annotation source is scanned, not just the clinical one: OncoKB and
ACCESS Heme also point at accessions that have since been withdrawn, and a list that names
a dead transcript cannot be compared against anything.

A transcript counts as missing when its accession is absent from the annotation of the
assembly it is recorded against -- Ensembl 87 / RefSeq GRCh37.p13 for GRCh37, Ensembl 111 /
RefSeq GRCh38.p14 for GRCh38. Two different problems hide behind that, and they are
separated in the `status` column:

  wrong_assembly  the id is alive in the other assembly. The list has recorded a
                  GRCh38-era id against GRCh37 (or the reverse). Usually harmless once
                  read on the right assembly, so the successor is the same id.
  withdrawn       the id exists in neither assembly. A real retirement, and the only case
                  where a replacement transcript has to be chosen.

Successors are proposed by ranked rule, and the rule that fired is recorded so the choice
can be argued with rather than taken on trust:

  1. MANE Select for the same gene, matched on protein sequence to the retired transcript
  2. MANE Select for the same gene (sequence unavailable to compare)
  3. the transcript the MSKCC GRCh38 override already uses for that gene
  4. the surviving transcript whose protein is most similar to the retired one
  5. the longest surviving protein-coding transcript
  6. none -- the gene has no surviving coding transcript

Rule 1 is the strongest because it means the replacement is not merely current but encodes
the same protein, so nothing a curator recorded against the retired id needs renumbering.

Output: files/output/retired_transcripts.tsv

Usage:
  python3 scripts/find_retired_transcripts.py
"""
from __future__ import annotations

import csv
import os
import pickle
import re
import sys
from collections import defaultdict
from difflib import SequenceMatcher

csv.field_size_limit(10_000_000)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FILES = os.path.join(ROOT, "files")
OUT_DIR = os.path.join(FILES, "output")
HARM = os.path.join(FILES, "harmonized")
OUT = os.path.join(OUT_DIR, "retired_transcripts.tsv")

# (label, path, columns, assembly). assembly None means "decide per column name".
SOURCES = [
    ("clinical_refseq", os.path.join(FILES, "isoform", "clinical", "output",
                                     "combined_gene_panels_final.tsv"), None, None),
    ("mskcc_isoform_grch37", os.path.join(HARM, "isoform",
                                          "isoform_overrides_at_mskcc_grch37.txt"),
     ["refseq_id", "enst_id"], "GRCh37"),
    ("mskcc_isoform_grch38", os.path.join(HARM, "isoform",
                                          "isoform_overrides_at_mskcc_grch38.txt"),
     ["refseq_id", "enst_id"], "GRCh38"),
    ("oncokb", os.path.join(FILES, "annotations", "oncokb", "output",
                            "oncokb_genes_merged.tsv"),
     ["GRCh37 Isoform", "GRCh37 RefSeq"], "GRCh37"),
    ("oncokb", os.path.join(FILES, "annotations", "oncokb", "output",
                            "oncokb_genes_merged.tsv"),
     ["GRCh38 Isoform", "GRCh38 RefSeq"], "GRCh38"),
]

ID_RE = re.compile(r"^(ENST\d+|[NX][MR]_\d+)")


def read_tsv(path):
    if not os.path.exists(path):
        print(f"  [WARN] missing {path}", file=sys.stderr)
        return []
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_proteins(name, id_col):
    out = {}
    path = os.path.join(OUT_DIR, name)
    if not os.path.exists(path):
        return out
    with open(path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            # keyed by accession on purpose here: a retired id has no surviving version
            out.setdefault(row[id_col].split(".")[0],
                           (row["gene_symbol"], row["protein_sequence"] or ""))
    return out


def load_existing():
    """base id -> True, per assembly, from the annotation each is recorded against."""
    existing = {"GRCh37": set(), "GRCh38": set()}
    for assembly, name in (("GRCh37", "Homo_sapiens.GRCh37.87.gtf.version_map"),
                           ("GRCh38", "Homo_sapiens.GRCh38.111.gtf.version_map")):
        path = os.path.join(FILES, "input", name)
        if os.path.exists(path):
            with open(path, "rb") as fh:
                existing[assembly] |= set(pickle.load(fh))
    for assembly, name in (("GRCh37", "refseq_versions_grch37.tsv"),
                           ("GRCh38", "refseq_versions_grch38.tsv")):
        path = os.path.join(OUT_DIR, name)
        if os.path.exists(path):
            with open(path, encoding="utf-8") as fh:
                next(fh, None)
                for line in fh:
                    # the index now spans every RefSeq release present, so an accession
                    # retired from the newest GFF but alive in an older one counts as
                    # present rather than withdrawn
                    existing[assembly].add(line.split("\t", 1)[0])
    return existing


def similarity(a, b):
    if not a or not b:
        return 0.0
    return SequenceMatcher(None, a, b, autojunk=False).ratio()


def main():
    existing = load_existing()
    print(f"annotation contents: GRCh37 {len(existing['GRCh37'])} ids, "
          f"GRCh38 {len(existing['GRCh38'])} ids")

    proteins = {
        ("GRCh37", "ensembl"): load_proteins("ensembl_transcripts_grch37.tsv",
                                             "ensembl_transcript_id"),
        ("GRCh38", "ensembl"): load_proteins("ensembl_transcripts_grch38.tsv",
                                             "ensembl_transcript_id"),
        ("GRCh37", "refseq"): load_proteins("refseq_transcripts_grch37.tsv",
                                            "refseq_transcript_id"),
        ("GRCh38", "refseq"): load_proteins("refseq_transcripts_grch38.tsv",
                                            "refseq_transcript_id"),
    }
    # gene -> surviving transcripts of that gene, per assembly
    by_gene = defaultdict(lambda: defaultdict(list))
    for (assembly, kind), table in proteins.items():
        for base, (gene, seq) in table.items():
            if gene and base in existing[assembly]:
                by_gene[assembly][gene].append((base, kind, seq))

    mane = {}
    for row in read_tsv(os.path.join(HARM, "isoform", "MANE.GRCh38.v1.2.summary.txt")):
        if row["MANE_status"] == "MANE Select":
            mane[row["current_gene_symbol"]] = {
                "ensembl": row["Ensembl_nuc"], "refseq": row["RefSeq_nuc"]}
    mskcc38 = {}
    for row in read_tsv(os.path.join(HARM, "isoform",
                                     "isoform_overrides_at_mskcc_grch38.txt")):
        if row["enst_id"]:
            mskcc38[row["current_gene_symbol"]] = row["enst_id"]

    # ---- collect every referenced id ----
    seen = {}
    for label, path, columns, assembly in SOURCES:
        rows = read_tsv(path)
        if not rows:
            continue
        cols = columns or [c for c in rows[0] if c.endswith(("_refseq", "_ensembl"))]
        for row in rows:
            gene = row.get("current_gene_symbol", "")
            for col in cols:
                value = (row.get(col) or "").strip().rstrip("*!")
                m = ID_RE.match(value)
                if not m:
                    continue
                base = m.group(1)
                build = assembly
                if build is None:
                    build = "GRCh38" if "h38" in col else "GRCh37"
                seen.setdefault((base, build), {"gene": gene, "sources": set()})
                seen[(base, build)]["sources"].add(f"{label}:{col}")

    retired = [(b, a, info) for (b, a), info in seen.items()
               if b not in existing[a]]
    print(f"referenced transcript ids: {len(seen)}; "
          f"absent from their assembly's annotation: {len(retired)}")

    out_rows = []
    for base, assembly, info in sorted(retired):
        gene = info["gene"]
        kind = "ensembl" if base.startswith("ENST") else "refseq"
        retired_seq = ""
        for build in ("GRCh37", "GRCh38"):
            found = proteins[(build, kind)].get(base)
            if found and found[1]:
                retired_seq = found[1]
                break

        other = "GRCh38" if assembly == "GRCh37" else "GRCh37"
        status = "wrong_assembly" if base in existing[other] else "withdrawn"

        successor = rule = ""
        if status == "wrong_assembly":
            out_rows.append({
                "retired_id": base, "assembly": assembly, "status": status,
                "gene": gene, "retired_protein_length": len(retired_seq) or "",
                "referenced_by": ",".join(sorted(info["sources"])),
                "successor": base,
                "successor_rule": f"0 same transcript, read against {other} instead",
            })
            continue
        candidates = by_gene["GRCh38"].get(gene, [])
        mane_entry = mane.get(gene)
        if mane_entry:
            mane_base = mane_entry[kind].split(".")[0]
            mane_seq = next((s for b, k, s in candidates if b == mane_base), "")
            if retired_seq and mane_seq and retired_seq == mane_seq:
                successor, rule = mane_entry[kind], \
                    "1 MANE Select, protein identical to the retired transcript"
            else:
                successor, rule = mane_entry[kind], (
                    "2 MANE Select"
                    + (f"; protein differs ({len(retired_seq)} aa vs {len(mane_seq)} aa)"
                       if retired_seq and mane_seq else "; sequences not comparable"))
        elif gene in mskcc38:
            successor, rule = mskcc38[gene], "3 transcript already used by MSKCC GRCh38"
        elif candidates and retired_seq:
            best = max(candidates, key=lambda c: similarity(retired_seq, c[2]))
            successor = best[0]
            rule = (f"4 most similar surviving transcript "
                    f"({similarity(retired_seq, best[2]) * 100:.1f}% identical)")
        elif candidates:
            best = max(candidates, key=lambda c: len(c[2]))
            successor, rule = best[0], "5 longest surviving transcript"
        else:
            rule = "6 no surviving transcript found for this gene"

        out_rows.append({
            "retired_id": base, "assembly": assembly, "status": status, "gene": gene,
            "retired_protein_length": len(retired_seq) or "",
            "referenced_by": ",".join(sorted(info["sources"])),
            "successor": successor, "successor_rule": rule,
        })

    os.makedirs(OUT_DIR, exist_ok=True)
    with open(OUT, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(out_rows[0]), delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)
    print(f"\nwrote {os.path.relpath(OUT, ROOT)}\n")
    for status in ("withdrawn", "wrong_assembly"):
        group = [r for r in out_rows if r["status"] == status]
        print(f"  === {status}: {len(group)} ===")
        for r in group:
            print(f"  {r['gene']:<10} {r['retired_id']:<18} {r['assembly']}  "
                  f"referenced by {r['referenced_by']}")
            print(f"             -> {r['successor'] or 'none'}   [{r['successor_rule']}]")


if __name__ == "__main__":
    main()
