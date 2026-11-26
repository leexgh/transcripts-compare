#!/usr/bin/env python3
"""Pre-step 1: harmonise gene identity across every isoform and annotation file.

Each input file gains four columns -- current_gene_symbol, hgnc_id, ensembl_gene_id,
entrez_gene_id -- so that every downstream join keys on one stable identity instead of a
symbol that may be a decade old.

Raw downloads are never modified. Harmonised copies are written to files/harmonized/,
mirroring the source layout, so the whole step can be re-run from a clean source tree.

Resolution is identifier-first, because a transcript id pins a gene unambiguously while an
outdated symbol can have been reused by a different gene:
  1. transcript id -> hgnc_id, via the prebuilt files/output/*_transcripts_*.tsv tables
  2. the file's symbol is already a current approved HGNC symbol
  3. the symbol is a previous symbol of exactly one current gene
  4. the symbol is an alias of exactly one current gene

Split genes (see SPLIT_GENES) are the exception to "one HGNC id, one gene". CDKN2A carries
two reading frames that behave as separate genes downstream, and which one a row means is
decided by the transcript it cites -- OncoKB curates CDKN2A entirely on p16INK4A, while
cancer hotspots is split across both frames.

Usage:
  python3 scripts/harmonize_symbols.py             # write files/harmonized/
  python3 scripts/harmonize_symbols.py --dry-run   # report only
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
OUT_ROOT = os.path.join(FILES, "harmonized")

HGNC = os.path.join(FILES, "isoform", "hgnc_complete_set_oct_07_2025.txt")

NEW_COLUMNS = ("current_gene_symbol", "hgnc_id", "ensembl_gene_id", "entrez_gene_id")

TRANSCRIPT_TABLES = [
    (os.path.join(FILES, "output", "ensembl_transcripts_grch38.tsv"), "ensembl_transcript_id"),
    (os.path.join(FILES, "output", "ensembl_transcripts_grch37.tsv"), "ensembl_transcript_id"),
    (os.path.join(FILES, "output", "refseq_transcripts_grch38.tsv"), "refseq_transcript_id"),
    (os.path.join(FILES, "output", "refseq_transcripts_grch37.tsv"), "refseq_transcript_id"),
]

# (path relative to files/, symbol column, columns that may hold a transcript id, delimiter)
TARGETS = [
    ("isoform/clinical/dmp_isoform_merged_overrides.txt",
     "gene_name", ["#isoform_override", "dmp_refseq_id"], "\t"),
    ("isoform/isoform_overrides_at_mskcc_grch37.txt",
     "gene_name", ["enst_id", "refseq_id"], "\t"),
    ("isoform/isoform_overrides_at_mskcc_grch38.txt",
     "gene_name", ["enst_id", "refseq_id"], "\t"),
    ("isoform/clinical/combined_gene_panels_3.txt",
     "Gene", ["Clinical_RefSeq_Transcript", "ACCESS_Heme_Ensembl", "ACCESS_Heme_RefSeq",
              "FORTE_h19_Ensembl", "FORTE_h38_Ensembl"], "\t"),
    ("isoform/genome_nexus_canonical_transcripts_per_hgnc_grch37.txt",
     "hgnc_symbol", ["mskcc_canonical_transcript", "ensembl_canonical_transcript"], "\t"),
    ("isoform/genome_nexus_canonical_transcripts_per_hgnc_grch38.txt",
     "hgnc_symbol", ["mskcc_canonical_transcript", "ensembl_canonical_transcript"], "\t"),
    ("isoform/MANE.GRCh38.v1.2.summary.txt",
     "symbol", ["Ensembl_nuc", "RefSeq_nuc"], "\t"),
    ("annotations/cancer_hotspots/hotspots_v2_v3_and_3d_grch37.txt",
     "hugo_symbol", ["transcript_id"], "\t"),
    ("annotations/cancer_hotspots/hotspots_v2_v3_and_3d_grch38.txt",
     "hugo_symbol", ["transcript_id"], "\t"),
    ("annotations/oncokb/oncokb_all_curated_genes_v7.7.tsv",
     "Hugo Symbol", ["GRCh38 Isoform", "GRCh37 Isoform", "GRCh38 RefSeq", "GRCh37 RefSeq"], "\t"),
    ("annotations/oncokb/oncokb_cancer_gene_list_v7.7.tsv",
     "Hugo Symbol", ["GRCh38 Isoform", "GRCh37 Isoform", "GRCh38 RefSeq", "GRCh37 RefSeq"], "\t"),
    ("annotations/oncokb/oncokb_all_actionable_variants_v7.7.tsv",
     "Hugo Symbol", ["GRCh38 Isoform", "GRCh37 Isoform", "GRCh38 RefSeq", "GRCh37 RefSeq"], "\t"),
    ("annotations/oncokb/oncokb_all_annotated_variants_v7.7.tsv",
     "Hugo Symbol", ["GRCh38 Isoform", "GRCh37 Isoform", "GRCh38 RefSeq", "GRCh37 RefSeq"], "\t"),
    ("annotations/germline_intronic_variants/all.csv",
     "Gene", ["CVRg transcripts"], ","),
    ("annotations/germline_intronic_variants/deep_intronic.csv",
     "Gene", ["Transcripts in CVRg"], ","),
    ("annotations/germline_intronic_variants/only_sinai_entry_in_clinvar.csv",
     "Gene", ["Transcripts in CVRg"], ","),
]

# files/annotations/clinvar/*.txt carry coordinates only, with no gene symbol to harmonise;
# they are joined to genes by interval overlap later in the pipeline instead.

# One HGNC id, two genes downstream. transcript base id -> gene key, plus the key to assume
# when a row cites no transcript at all.
SPLIT_GENES = {
    "HGNC:1787": {
        "default": "CDKN2Ap14ARF",
        "by_transcript": {
            "ENST00000579755": "CDKN2Ap14ARF",
            "NM_058195": "CDKN2Ap14ARF",
            "ENST00000304494": "CDKN2Ap16INK4A",
            "NM_000077": "CDKN2Ap16INK4A",
        },
        # spellings seen in the source files, normalised to the two canonical keys
        "by_symbol": {
            "cdkn2ap14arf": "CDKN2Ap14ARF",
            "cdkn2a(p14)": "CDKN2Ap14ARF",
            "cdkn2a(p14arf)": "CDKN2Ap14ARF",
            "cdkn2ap16ink4a": "CDKN2Ap16INK4A",
            "cdkn2a(p16)": "CDKN2Ap16INK4A",
        },
    },
}
# Symbols that look unresolvable but are really a split-gene spelling; map them to the
# parent HGNC id before resolution so rule 1-4 never see them.
SPLIT_SYMBOL_TO_HGNC = {
    sym: hgnc_id
    for hgnc_id, cfg in SPLIT_GENES.items()
    for sym in cfg["by_symbol"]
}

NULLS = {"", "na", "n/a", "none", "null", "nan", "false", "true", "."}
TRANSCRIPT_RE = re.compile(r"\b((?:ENST\d+|[NX][MR]_\d+)(?:\.\d+)?)\b")

# Files whose rows are ragged because one free-text column contains unquoted commas.
# The columns before it and after it are fixed in number, so the overflow fields can be
# folded back into that column. path -> (fields before the overflow column, its name,
# fields after it). Validated per row by VALIDATORS below.
RAGGED_CSV = {
    "annotations/germline_intronic_variants/all.csv": (8, "Comments", 3),
    "annotations/germline_intronic_variants/deep_intronic.csv": (8, "Comments", 3),
    "annotations/germline_intronic_variants/only_sinai_entry_in_clinvar.csv":
        (8, "Comments", 3),
}
# A repaired row must satisfy this, otherwise the fold-back guessed wrong and we say so.
CHROMOSOMES = {str(n) for n in range(1, 23)} | {"X", "Y", "MT", "M"}


def _germline_row_ok(values):
    chrom, start = values[3].strip(), values[4].strip()
    return chrom in CHROMOSOMES and (start == "" or start.isdigit())


VALIDATORS = {path: _germline_row_ok for path in RAGGED_CSV}


def read_ragged_csv(path, rel_path):
    """Parse a CSV whose free-text column holds unquoted commas.

    csv.DictReader shifts every later column on those rows -- the ClinVar id ends up
    holding a fragment of the comment -- so instead split on commas and fold the overflow
    fields back into the column they escaped from.
    """
    n_prefix, overflow_col, n_suffix = RAGGED_CSV[rel_path]
    validate = VALIDATORS.get(rel_path)
    with open(path, encoding="utf-8-sig", newline="") as fh:
        lines = [ln.rstrip("\r\n") for ln in fh if ln.strip()]

    header = next(csv.reader([lines[0]]))
    expected = len(header)
    rows, repaired, bad = [], 0, []
    for lineno, line in enumerate(lines[1:], start=2):
        values = next(csv.reader([line]))
        if len(values) > expected:
            head = values[:n_prefix]
            tail = values[len(values) - n_suffix:]
            middle = ",".join(values[n_prefix:len(values) - n_suffix])
            values = head + [middle] + tail
            repaired += 1
        elif len(values) < expected:
            values = values + [""] * (expected - len(values))
        if validate and not validate(values):
            bad.append(lineno)
        rows.append(dict(zip(header, values)))

    if repaired:
        print(f"  [repaired] {repaired} ragged rows folded back into '{overflow_col}'")
    if bad:
        print(f"  [WARN] {len(bad)} rows failed validation after repair: "
              f"lines {bad[:10]}", file=sys.stderr)
    return header, rows


def clean(value):
    if value is None:
        return ""
    v = str(value).strip()
    return "" if v.lower() in NULLS else v


def as_int_id(value):
    """The HGNC dump stores entrez_id float-formatted ("1029.0"); emit a plain integer."""
    v = clean(value)
    if re.fullmatch(r"\d+\.0+", v):
        return v.split(".", 1)[0]
    return v


def base_id(transcript_id):
    """Drop the version suffix; these files mix versioned and unversioned ids."""
    return clean(transcript_id).split(".", 1)[0]


def transcript_ids_in(value):
    """Every transcript id in a cell -- some columns hold lists, not single ids."""
    return [m.group(1) for m in TRANSCRIPT_RE.finditer(value or "")]


class HgncIndex:
    def __init__(self, path):
        self.symbol_to_id = {}
        self.id_to_symbol = {}
        self.id_to_ensembl = {}
        self.id_to_entrez = {}
        self.prev_to_ids = defaultdict(set)
        self.alias_to_ids = defaultdict(set)
        with open(path, encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if clean(row.get("name")) == "entry withdrawn":
                    continue
                hgnc_id, symbol = clean(row.get("hgnc_id")), clean(row.get("symbol"))
                if not hgnc_id or not symbol:
                    continue
                self.symbol_to_id[symbol] = hgnc_id
                self.id_to_symbol[hgnc_id] = symbol
                self.id_to_ensembl[hgnc_id] = clean(row.get("ensembl_gene_id"))
                self.id_to_entrez[hgnc_id] = as_int_id(row.get("entrez_id"))
                for field, target in (("prev_symbol", self.prev_to_ids),
                                      ("alias_symbol", self.alias_to_ids)):
                    for name in clean(row.get(field)).strip('"').split("|"):
                        name = clean(name)
                        if name:
                            target[name.lower()].add(hgnc_id)

    def unique(self, mapping, symbol):
        ids = mapping.get(clean(symbol).lower()) or set()
        # A symbol reused by more than one current gene cannot be resolved by name alone.
        return next(iter(ids)) if len(ids) == 1 else None


def load_transcript_to_hgnc(paths):
    """transcript base id -> hgnc_id, keeping only ids that map to a single gene."""
    candidates = defaultdict(set)
    for path, id_col in paths:
        if not os.path.exists(path):
            print(f"[WARN] missing {path}", file=sys.stderr)
            continue
        with open(path, encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                tid, hgnc_id = base_id(row.get(id_col)), clean(row.get("hgnc_id"))
                if tid and hgnc_id:
                    candidates[tid].add(hgnc_id)
    return {t: next(iter(ids)) for t, ids in candidates.items() if len(ids) == 1}


def resolve(symbol, transcript_ids, hgnc, tx_to_hgnc):
    """(hgnc_id, rule, conflict) for one row."""
    split_id = SPLIT_SYMBOL_TO_HGNC.get(symbol.lower())
    if split_id:
        return split_id, "split_gene_symbol", ""

    by_symbol = hgnc.symbol_to_id.get(symbol)
    by_tx = None
    for tid in transcript_ids:
        by_tx = tx_to_hgnc.get(base_id(tid))
        if by_tx:
            break
    conflict = ""
    if by_tx and by_symbol and by_tx != by_symbol:
        # An approved symbol beats the transcript. Readthrough and antisense loci
        # (BORCS8-MEF2B, DDIT4-AS1) share transcripts with a component gene, so the
        # transcript table maps them to that component and would silently merge two
        # distinct genes. The reuse risk that motivates transcript-first only exists for
        # symbols that are no longer approved, which is the branch below.
        conflict = f"{symbol} (approved) vs transcript -> {hgnc.id_to_symbol.get(by_tx, by_tx)}"
        return by_symbol, "current_symbol", conflict
    if by_tx:
        return by_tx, "transcript_id", conflict
    if by_symbol:
        return by_symbol, "current_symbol", conflict
    for mapping, rule in ((hgnc.prev_to_ids, "prev_symbol"), (hgnc.alias_to_ids, "alias_symbol")):
        found = hgnc.unique(mapping, symbol)
        if found:
            return found, rule, conflict
    return "", "unresolved", conflict


def gene_key(hgnc_id, symbol, transcript_ids, hgnc):
    """Approved symbol, except for split genes where the cited transcript picks the frame."""
    cfg = SPLIT_GENES.get(hgnc_id)
    if not cfg:
        return hgnc.id_to_symbol.get(hgnc_id, "")
    for tid in transcript_ids:
        key = cfg["by_transcript"].get(base_id(tid))
        if key:
            return key
    key = cfg["by_symbol"].get(clean(symbol).lower())
    return key or cfg["default"]


def process(rel_path, symbol_col, transcript_cols, delimiter, hgnc, tx_to_hgnc, dry_run):
    src = os.path.join(FILES, rel_path)
    if not os.path.exists(src):
        print(f"[ERROR] missing {rel_path}", file=sys.stderr)
        return False

    print(f"\n=== {rel_path} ===")
    if rel_path in RAGGED_CSV:
        header, rows = read_ragged_csv(src, rel_path)
    else:
        # utf-8-sig: several of the clinical CSVs were exported from Excel with a BOM.
        with open(src, encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh, delimiter=delimiter)
            header = [h for h in (reader.fieldnames or [])]
            rows = list(reader)

    if symbol_col not in header:
        print(f"[ERROR] {rel_path}: no '{symbol_col}' column", file=sys.stderr)
        return False
    present_tx_cols = [c for c in transcript_cols if c in header]
    missing_tx_cols = [c for c in transcript_cols if c not in header]

    stats = defaultdict(int)
    changed, conflicts, unresolved, split_counts = [], [], [], defaultdict(int)
    for row in rows:
        symbol = clean(row.get(symbol_col))
        tids = [t for c in present_tx_cols for t in transcript_ids_in(row.get(c))]
        hgnc_id, rule, conflict = resolve(symbol, tids, hgnc, tx_to_hgnc)
        key = gene_key(hgnc_id, symbol, tids, hgnc) if hgnc_id else ""

        row["current_gene_symbol"] = key or symbol
        row["hgnc_id"] = hgnc_id
        row["ensembl_gene_id"] = hgnc.id_to_ensembl.get(hgnc_id, "")
        row["entrez_gene_id"] = hgnc.id_to_entrez.get(hgnc_id, "")

        stats[rule] += 1
        if hgnc_id in SPLIT_GENES:
            split_counts[key] += 1
        if key and key != symbol:
            changed.append((symbol, key, rule))
        if conflict:
            conflicts.append(conflict)
        if rule == "unresolved" and symbol:
            unresolved.append(symbol)

    # A file may already carry some of these columns (the genome nexus and MANE dumps do);
    # overwrite the values but never duplicate the column.
    out_header = header + [c for c in NEW_COLUMNS if c not in header]

    print(f"  rows: {len(rows)}")
    if missing_tx_cols:
        print(f"  [note] transcript columns not in this file: {missing_tx_cols}")
    for rule in ("transcript_id", "current_symbol", "prev_symbol", "alias_symbol",
                 "split_gene_symbol", "unresolved"):
        if stats[rule]:
            print(f"    resolved by {rule:<18} {stats[rule]}")
    if split_counts:
        print(f"  split genes: {dict(split_counts)}")
    uniq_changed = sorted(set(changed))
    print(f"  symbol updated: {len(uniq_changed)} distinct")
    for old, new, rule in uniq_changed[:25]:
        print(f"    {old:<20} -> {new:<20} ({rule})")
    if len(uniq_changed) > 25:
        print(f"    ... and {len(uniq_changed) - 25} more")
    if conflicts:
        uniq = sorted(set(conflicts))
        print(f"  symbol disagrees with transcript-derived gene: {len(uniq)} (transcript wins)")
        for c in uniq[:15]:
            print(f"    {c}")
        if len(uniq) > 15:
            print(f"    ... and {len(uniq) - 15} more")
    if unresolved:
        uniq = sorted(set(unresolved))
        print(f"  UNRESOLVED symbols: {len(uniq)} -> {uniq[:15]}")

    if not dry_run:
        dst = os.path.join(OUT_ROOT, rel_path)
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        with open(dst, "w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=out_header, delimiter=delimiter,
                                    lineterminator="\n", extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows)
        print(f"  WROTE files/harmonized/{rel_path}")
    return True


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dry-run", action="store_true", help="report only, write nothing")
    ap.add_argument("--only", help="substring filter on the file path")
    args = ap.parse_args()

    hgnc = HgncIndex(HGNC)
    print(f"HGNC: {len(hgnc.symbol_to_id)} approved symbols from {os.path.basename(HGNC)}")
    tx_to_hgnc = load_transcript_to_hgnc(TRANSCRIPT_TABLES)
    print(f"transcript -> hgnc_id: {len(tx_to_hgnc)} unambiguous transcript ids")

    ok = 0
    targets = [t for t in TARGETS if not args.only or args.only in t[0]]
    for rel_path, symbol_col, transcript_cols, delimiter in targets:
        if process(rel_path, symbol_col, transcript_cols, delimiter, hgnc, tx_to_hgnc,
                   args.dry_run):
            ok += 1
    print(f"\n{ok}/{len(targets)} files harmonised"
          f"{' (dry run)' if args.dry_run else f' -> {os.path.relpath(OUT_ROOT, ROOT)}/'}")


if __name__ == "__main__":
    main()
