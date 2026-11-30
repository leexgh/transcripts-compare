#!/usr/bin/env python3
"""Pre-step 2: merge the four OncoKB dumps into one gene file and one variant file.

Inputs are the harmonised copies from scripts/harmonize_symbols.py, so every row already
carries current_gene_symbol / hgnc_id / ensembl_gene_id / entrez_gene_id and CDKN2A is
already split into its two reading frames.

  oncokb_all_curated_genes + oncokb_cancer_gene_list   -> oncokb_genes_merged.tsv
  oncokb_all_annotated_variants + oncokb_all_actionable_variants
                                                       -> oncokb_variants_merged.tsv

Merge rule throughout: a column whose value is the same across the rows being merged is
kept once; a column whose values differ keeps every distinct non-empty value, joined by
" | ".

Two structural details drive the keys:

  Genes are keyed on the gene alone, but 109 genes appear twice in the curated dump as a
  Somatic row and a Germline row with different Summary and evidence levels. Those columns
  are emitted setting-qualified ("Somatic: ... | Germline: ...") so the two curations stay
  distinguishable after the collapse.

  Variants are keyed on (gene, alteration, setting) rather than (gene, alteration). OncoKB
  curates the two settings independently and they can disagree in substance -- CDKN2A
  p16INK4A Deletion is "Oncogenic / Loss-of-function" somatically and "Pathogenic /
  Unknown" in the germline. Collapsing those into one row would blend two different claims.
  This affects exactly 2 alterations; every other alteration yields a single row.

Within one variant, the actionable dump contributes many (cancer type, level, drugs)
entries. Those columns are emitted as index-aligned parallel lists -- entry i of Cancer
Type goes with entry i of Level and of Drugs(s) -- so the correspondence survives.

Also reports whether OncoKB's Ensembl transcripts agree with the MSKCC isoform overrides
(Ensembl ids only; RefSeq ids are ignored by request).

Usage:
  python3 scripts/merge_oncokb.py
"""
from __future__ import annotations

import csv
import os
import sys
from collections import defaultdict, OrderedDict

csv.field_size_limit(10_000_000)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FILES = os.path.join(ROOT, "files")
SRC = os.path.join(FILES, "harmonized", "annotations", "oncokb")
OUT = os.path.join(FILES, "annotations", "oncokb", "output")
ISOFORM = os.path.join(FILES, "harmonized", "isoform")

JOIN = " | "
# OncoKB's canonical transcript is Ensembl, and its ids are published bare. A GRCh37 id is
# the Ensembl 87 (GRCh37 archive) transcript; a GRCh38 id is Ensembl 111. Versions are
# added from those maps so nothing downstream has to match on a bare accession.
ENSEMBL_RELEASE_FOR = {"GRCh37 Isoform": "GRCh37", "GRCh38 Isoform": "GRCh38"}
IDENTITY = ["current_gene_symbol", "hgnc_id", "ensembl_gene_id", "entrez_gene_id"]
TRANSCRIPT_COLS = ["GRCh37 Isoform", "GRCh37 RefSeq", "GRCh38 Isoform", "GRCh38 RefSeq"]

# Curated-gene columns whose value depends on the Somatic/Germline setting.
SETTING_QUALIFIED = ["Summary", "Highest Level of Evidence(sensitivity)",
                     "Highest Level of Evidence(resistance)"]
# Actionable-variant columns that must stay index-aligned with one another.
ALIGNED = ["Cancer Type", "Level", "Solid Propagation Level", "Liquid Propagation Level",
           "Drugs(s)"]


def read_tsv(name, directory=SRC):
    path = os.path.join(directory, name)
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def nonempty(values):
    """Distinct non-empty values, first-seen order preserved."""
    return list(OrderedDict.fromkeys(v.strip() for v in values if v and v.strip()))


def collapse(rows, column):
    return JOIN.join(nonempty(r.get(column, "") for r in rows))


def collapse_qualified(rows, column, label_col="Setting"):
    """Distinct values, each tagged with the setting it came from when they disagree."""
    values = nonempty(r.get(column, "") for r in rows)
    if len(values) <= 1:
        return values[0] if values else ""
    seen, parts = set(), []
    for r in rows:
        value = (r.get(column) or "").strip()
        label = (r.get(label_col) or "").strip()
        if value and (label, value) not in seen:
            seen.add((label, value))
            parts.append(f"{label}: {value}" if label else value)
    return JOIN.join(parts)


def merge_genes():
    curated = read_tsv("oncokb_all_curated_genes_v7.7.tsv")
    genelist = read_tsv("oncokb_cancer_gene_list_v7.7.tsv")

    curated_only = [c for c in curated[0] if c not in genelist[0]]
    genelist_only = [c for c in genelist[0] if c not in curated[0]]
    shared = [c for c in curated[0] if c in genelist[0] and c not in IDENTITY]

    by_gene = defaultdict(lambda: {"curated": [], "genelist": []})
    for row in curated:
        by_gene[row["current_gene_symbol"]]["curated"].append(row)
    for row in genelist:
        by_gene[row["current_gene_symbol"]]["genelist"].append(row)

    header = (IDENTITY + shared + curated_only + genelist_only
              + [f"{c} Versioned" for c in ENSEMBL_RELEASE_FOR]
              + ["in_curated_genes", "in_cancer_gene_list", "source_row_count"])
    out_rows = []
    for gene in sorted(by_gene):
        group = by_gene[gene]
        allrows = group["curated"] + group["genelist"]
        row = {c: allrows[0].get(c, "") for c in IDENTITY}
        for c in shared:
            row[c] = collapse(allrows, c)
        for c in curated_only:
            src = group["curated"]
            row[c] = (collapse_qualified(src, c) if c in SETTING_QUALIFIED
                      else collapse(src, c))
        for c in genelist_only:
            row[c] = collapse(group["genelist"], c)
        row["in_curated_genes"] = "TRUE" if group["curated"] else "FALSE"
        row["in_cancer_gene_list"] = "TRUE" if group["genelist"] else "FALSE"
        row["source_row_count"] = str(len(allrows))
        out_rows.append(row)

    add_isoform_versions(out_rows)
    write(os.path.join(OUT, "oncokb_genes_merged.tsv"), header, out_rows)
    both = sum(1 for r in out_rows
               if r["in_curated_genes"] == "TRUE" and r["in_cancer_gene_list"] == "TRUE")
    print(f"  genes: {len(curated)} curated + {len(genelist)} cancer-gene-list "
          f"-> {len(out_rows)} rows")
    print(f"    in both files: {both} | curated only: "
          f"{sum(1 for r in out_rows if r['in_cancer_gene_list'] == 'FALSE')} | "
          f"list only: {sum(1 for r in out_rows if r['in_curated_genes'] == 'FALSE')}")
    print(f"    collapsed Somatic+Germline curated rows: "
          f"{sum(1 for r in out_rows if int(r['source_row_count']) > 2)}")
    return out_rows


def merge_variants():
    annotated = read_tsv("oncokb_all_annotated_variants_v7.7.tsv")
    actionable = read_tsv("oncokb_all_actionable_variants_v7.7.tsv")

    annotated_only = [c for c in annotated[0] if c not in actionable[0]]
    shared = [c for c in annotated[0] if c in actionable[0] and c not in IDENTITY]

    def key(row):
        return (row["hgnc_id"], row["current_gene_symbol"],
                row["Alteration"], row["Setting"])

    by_var = defaultdict(lambda: {"annotated": [], "actionable": []})
    for row in annotated:
        by_var[key(row)]["annotated"].append(row)
    for row in actionable:
        by_var[key(row)]["actionable"].append(row)

    header = (IDENTITY + shared + annotated_only + ALIGNED
              + [f"{c} Versioned" for c in ENSEMBL_RELEASE_FOR]
              + ["in_annotated", "in_actionable", "actionable_entry_count"])
    out_rows = []
    for k in sorted(by_var):
        group = by_var[k]
        allrows = group["annotated"] + group["actionable"]
        row = {c: allrows[0].get(c, "") for c in IDENTITY}
        for c in shared:
            row[c] = collapse(allrows, c)
        for c in annotated_only:
            row[c] = collapse(group["annotated"], c)
        # Parallel lists: one entry per actionable row, so index i lines up across columns.
        for c in ALIGNED:
            row[c] = JOIN.join((r.get(c) or "").strip() for r in group["actionable"])
        row["in_annotated"] = "TRUE" if group["annotated"] else "FALSE"
        row["in_actionable"] = "TRUE" if group["actionable"] else "FALSE"
        row["actionable_entry_count"] = str(len(group["actionable"]))
        out_rows.append(row)

    add_isoform_versions(out_rows)
    write(os.path.join(OUT, "oncokb_variants_merged.tsv"), header, out_rows)
    split = defaultdict(int)
    for r in out_rows:
        split[r["Setting"]] += 1
    print(f"  variants: {len(annotated)} annotated + {len(actionable)} actionable "
          f"-> {len(out_rows)} rows")
    print(f"    by setting: {dict(split)}")
    print(f"    with therapeutic entries: "
          f"{sum(1 for r in out_rows if r['in_actionable'] == 'TRUE')} | "
          f"annotated only: {sum(1 for r in out_rows if r['in_actionable'] == 'FALSE')} | "
          f"actionable with no annotation: "
          f"{sum(1 for r in out_rows if r['in_annotated'] == 'FALSE')}")
    return out_rows


def load_protein_sequences():
    """(assembly, bare ENST) -> protein sequence, from the prebuilt transcript tables."""
    seqs = {}
    for build, name in (("GRCh37", "ensembl_transcripts_grch37.tsv"),
                        ("GRCh38", "ensembl_transcripts_grch38.tsv")):
        path = os.path.join(FILES, "output", name)
        if not os.path.exists(path):
            print(f"  [WARN] missing {path}; protein comparison skipped", file=sys.stderr)
            continue
        with open(path, encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                seqs[(build, row["ensembl_transcript_id"].split(".")[0])] = \
                    row["protein_sequence"]   # Ensembl tables carry one version each
    return seqs


def compare_proteins(seqs, build, oncokb_enst, mskcc_enst):
    """Whether two transcript ids actually mean different proteins."""
    a = seqs.get((build, oncokb_enst))
    b = seqs.get((build, mskcc_enst))
    if a is None or b is None:
        return "sequence unavailable", len(a or ""), len(b or "")
    if a == b:
        return "protein identical", len(a), len(b)
    if len(a) == len(b):
        return "residues differ", len(a), len(b)
    return "length differs", len(a), len(b)


def check_transcripts(genes):
    """Compare OncoKB Ensembl transcripts against the MSKCC isoform overrides.

    A differing transcript id is not automatically a problem: most of the GRCh38
    disagreements are the same protein under a newer Ensembl id, which shifts nothing.
    The protein comparison separates those from the ones that genuinely move or drop
    residues, which are the cases that can relocate an OncoKB variant.
    """
    print("\n[3/3] OncoKB vs MSKCC isoform overrides (Ensembl ids only)")
    seqs = load_protein_sequences()
    report = []
    for build, override_file, oncokb_col in (
            ("GRCh37", "isoform_overrides_at_mskcc_grch37.txt", "GRCh37 Isoform"),
            ("GRCh38", "isoform_overrides_at_mskcc_grch38.txt", "GRCh38 Isoform")):
        overrides = {}
        for row in read_tsv(override_file, ISOFORM):
            enst = (row.get("enst_id") or "").split(".")[0]
            if enst:
                overrides.setdefault(row["current_gene_symbol"], set()).add(enst)

        same = diff = missing = 0
        for g in genes:
            gene = g["current_gene_symbol"]
            oncokb = {t.split(".")[0] for t in nonempty([g.get(oncokb_col, "")])}
            mskcc = overrides.get(gene)
            if not oncokb or not mskcc:
                missing += 1
                continue
            if oncokb & mskcc:
                same += 1
            else:
                diff += 1
                o, m = sorted(oncokb)[0], sorted(mskcc)[0]
                status, o_len, m_len = compare_proteins(seqs, build, o, m)
                report.append({
                    "assembly": build, "gene": gene,
                    "oncokb_enst": JOIN.join(sorted(oncokb)),
                    "mskcc_override_enst": JOIN.join(sorted(mskcc)),
                    "protein_status": status,
                    "oncokb_aa_length": str(o_len), "mskcc_aa_length": str(m_len),
                })
        total = same + diff
        pct = f"{100 * same / total:.1f}%" if total else "n/a"
        print(f"  {build}: {same}/{total} agree ({pct}), {diff} differ by id, "
              f"{missing} not comparable (gene absent from one side)")
        by_status = defaultdict(int)
        for r in report:
            if r["assembly"] == build:
                by_status[r["protein_status"]] += 1
        for status, n in sorted(by_status.items()):
            print(f"      {status:<22} {n}")

    path = os.path.join(OUT, "oncokb_vs_mskcc_transcript_diff.tsv")
    write(path, ["assembly", "gene", "oncokb_enst", "mskcc_override_enst",
                 "protein_status", "oncokb_aa_length", "mskcc_aa_length"], report)
    for build in ("GRCh37", "GRCh38"):
        rows = [r for r in report
                if r["assembly"] == build and r["protein_status"] != "protein identical"]
        if rows:
            print(f"  {build}: {len(rows)} with a real protein difference "
                  f"(first 10):")
            for r in rows[:10]:
                print(f"    {r['gene']:<12} {r['protein_status']:<16} "
                      f"{r['oncokb_aa_length']}aa vs {r['mskcc_aa_length']}aa")


def write(path, header, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=header, delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    print(f"    wrote {os.path.relpath(path, ROOT)} ({len(rows)} rows)")


def add_isoform_versions(rows):
    """Add '<col> Versioned' for each OncoKB Ensembl isoform column."""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from lib_ids import VersionResolver
    resolver = VersionResolver()
    stats = defaultdict(int)
    for row in rows:
        for column, assembly in ENSEMBL_RELEASE_FOR.items():
            raw = (row.get(column) or "").strip()
            if not raw:
                row[f"{column} Versioned"] = ""
                continue
            completed, _ = resolver.resolve(raw, assembly)
            row[f"{column} Versioned"] = completed
            stats[f"{assembly} versioned" if "." in completed
                  else f"{assembly} not in the release"] += 1
    print(f"    isoform versions: {dict(stats)}")
    return rows


def main():
    if not os.path.isdir(SRC):
        sys.exit(f"missing {SRC}; run scripts/harmonize_symbols.py first")
    print("[1/3] merging gene files")
    genes = merge_genes()
    print("\n[2/3] merging variant files")
    merge_variants()
    check_transcripts(genes)


if __name__ == "__main__":
    main()
