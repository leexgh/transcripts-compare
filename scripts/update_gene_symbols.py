#!/usr/bin/env python3
"""Add current_gene_symbol and hgnc_id to the isoform override and gene panel files.

Gene symbols in these files were recorded over several years and some are no longer the
approved HGNC symbol. Resolution is deliberately identifier-first: a transcript id pins a
gene unambiguously, whereas an outdated symbol can have been reused by a different gene
(the reason a plain prev_symbol lookup is not trusted on its own here).

Order of resolution, most reliable first:
  1. transcript id -> hgnc_id, via the prebuilt files/output/*_transcripts_*.tsv tables
  2. the file's symbol is already a current approved HGNC symbol
  3. the symbol is a previous symbol of exactly one current gene
  4. the symbol is an alias of exactly one current gene

Each row records which rule fired in resolved_by, and rows whose symbol disagrees with the
transcript-derived gene are reported, because those are the ones worth a human look.

Usage:
  python3 scripts/update_gene_symbols.py            # rewrite both files in place
  python3 scripts/update_gene_symbols.py --dry-run  # report only, write nothing
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FILES = os.path.join(ROOT, "files")

HGNC = os.path.join(FILES, "isoform", "hgnc_complete_set_oct_07_2025.txt")
TARGETS = [
    # (path, symbol column, columns that may hold a transcript id)
    (os.path.join(FILES, "isoform", "Iv7_dmp_isoform_merged_overrides.txt"),
     "gene_name", ["#isoform_override", "dmp_refseq_id"]),
    (os.path.join(FILES, "isoform", "combined_gene_panels.txt"),
     "Gene", ["Clinical_RefSeq_Transcript"]),
]
TRANSCRIPT_TABLES = [
    (os.path.join(FILES, "output", "ensembl_transcripts_grch38.tsv"), "ensembl_transcript_id"),
    (os.path.join(FILES, "output", "ensembl_transcripts_grch37.tsv"), "ensembl_transcript_id"),
    (os.path.join(FILES, "output", "refseq_transcripts_grch38.tsv"), "refseq_transcript_id"),
    (os.path.join(FILES, "output", "refseq_transcripts_grch37.tsv"), "refseq_transcript_id"),
]

NULLS = {"", "na", "n/a", "none", "null", "nan", "false", "true", "."}


def clean(value):
    if value is None:
        return ""
    v = str(value).strip()
    return "" if v.lower() in NULLS else v


def base_id(transcript_id):
    """Drop the version suffix; these files mix versioned and unversioned ids."""
    return clean(transcript_id).split(".", 1)[0]


class HgncIndex:
    def __init__(self, path):
        self.symbol_to_id = {}
        self.id_to_symbol = {}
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
    """(hgnc_id, rule, conflicting_transcript_gene) for one row."""
    by_symbol = hgnc.symbol_to_id.get(symbol)
    by_tx = None
    for tid in transcript_ids:
        by_tx = tx_to_hgnc.get(base_id(tid))
        if by_tx:
            break
    conflict = ""
    if by_tx and by_symbol and by_tx != by_symbol:
        # Trust the transcript, but surface the disagreement rather than hiding it.
        conflict = f"{symbol} -> {hgnc.id_to_symbol.get(by_tx, by_tx)}"
    if by_tx:
        return by_tx, "transcript_id", conflict
    if by_symbol:
        return by_symbol, "current_symbol", conflict
    for mapping, rule in ((hgnc.prev_to_ids, "prev_symbol"), (hgnc.alias_to_ids, "alias_symbol")):
        found = hgnc.unique(mapping, symbol)
        if found:
            return found, rule, conflict
    return "", "unresolved", conflict


def process(path, symbol_col, transcript_cols, hgnc, tx_to_hgnc, dry_run):
    with open(path, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
        header = list(rows[0].keys()) if rows else []
    if symbol_col not in header:
        print(f"[ERROR] {path}: no '{symbol_col}' column", file=sys.stderr)
        return None

    stats = defaultdict(int)
    changed, conflicts, unresolved = [], [], []
    for row in rows:
        symbol = clean(row.get(symbol_col))
        tids = [row.get(c) for c in transcript_cols if c in row]
        hgnc_id, rule, conflict = resolve(symbol, tids, hgnc, tx_to_hgnc)
        current = hgnc.id_to_symbol.get(hgnc_id, "") if hgnc_id else ""
        row["current_gene_symbol"] = current or symbol
        row["hgnc_id"] = hgnc_id
        stats[rule] += 1
        if current and current != symbol:
            changed.append((symbol, current, rule))
        if conflict:
            conflicts.append((symbol, conflict, rule))
        if rule == "unresolved":
            unresolved.append(symbol)

    out_header = header + [c for c in ("current_gene_symbol", "hgnc_id") if c not in header]
    print(f"\n=== {os.path.relpath(path, ROOT)} ===")
    print(f"  rows: {len(rows)}")
    for rule in ("transcript_id", "current_symbol", "prev_symbol", "alias_symbol", "unresolved"):
        if stats[rule]:
            print(f"    resolved by {rule:<16} {stats[rule]}")
    print(f"  symbol updated: {len(changed)}")
    for old, new, rule in sorted(set(changed))[:40]:
        print(f"    {old:<18} -> {new:<18} ({rule})")
    if len(set(changed)) > 40:
        print(f"    ... and {len(set(changed)) - 40} more")
    if conflicts:
        print(f"  symbol disagrees with transcript-derived gene: {len(conflicts)} (transcript wins)")
        for old, c, rule in sorted(set(conflicts))[:20]:
            print(f"    {c}")
    if unresolved:
        print(f"  unresolved symbols: {len(set(unresolved))} -> {sorted(set(unresolved))[:20]}")

    if not dry_run:
        with open(path, "w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=out_header, delimiter="\t",
                                    lineterminator="\n", extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows)
        print(f"  WROTE {len(rows)} rows with current_gene_symbol + hgnc_id")
    return stats


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dry-run", action="store_true", help="report only, do not write")
    args = ap.parse_args()

    hgnc = HgncIndex(HGNC)
    print(f"HGNC: {len(hgnc.symbol_to_id)} approved symbols from {os.path.basename(HGNC)}")
    tx_to_hgnc = load_transcript_to_hgnc(TRANSCRIPT_TABLES)
    print(f"transcript -> hgnc_id: {len(tx_to_hgnc)} unambiguous transcript ids")

    for path, symbol_col, transcript_cols in TARGETS:
        if not os.path.exists(path):
            print(f"[ERROR] missing {path}", file=sys.stderr)
            continue
        process(path, symbol_col, transcript_cols, hgnc, tx_to_hgnc, args.dry_run)


if __name__ == "__main__":
    main()
