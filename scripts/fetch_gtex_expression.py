#!/usr/bin/env python3
"""Pre-step 5: fetch per-transcript GTEx expression for the gene universe.

GTEx publishes several releases, each quantified against a different GENCODE annotation.
The newest is tried first because it is both closest to the Ensembl 111 used everywhere
else and the only one that carries recently minted accessions:

  gtex_v11 -> GENCODE v47 (~Ensembl 113)   <- primary
  gtex_v10 -> GENCODE v39 (~Ensembl 105)
  gtex_v8  -> GENCODE v26 (~Ensembl 88)

Querying only v10 silently reported newer transcripts as absent: PBRM1's
ENST00000707071.1 is not in GENCODE v39 at all, yet v11 ranks it 2nd of 21 transcripts for
the gene at 1.33 TPM. Always check the dataset list (/api/v2/metadata/dataset) before
assuming an accession is missing rather than unqueried.

Transcripts are matched on the bare ENST, since GTEx carries its own version suffix. The
two datasets come from different quantification pipelines and their TPMs are not
comparable, so the dataset each number came from is recorded per row.

Two requests per gene: resolve the versioned gencodeId, then pull every transcript-tissue
median. itemsPerPage is set high because the default of 250 silently truncates any gene
with more than ~4 transcripts across 54 tissues.

Responses are cached per gene under files/annotations/gtex/cache/, so an interrupted run
resumes without refetching. Delete the cache to force a refresh.

Usage:
  python3 scripts/fetch_gtex_expression.py            # fetch anything not cached
  python3 scripts/fetch_gtex_expression.py --limit 20 # smoke test on 20 genes
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import statistics
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FILES = os.path.join(ROOT, "files")
UNIVERSE = os.path.join(FILES, "output", "gene_universe.tsv")
OUT_DIR = os.path.join(FILES, "annotations", "gtex")
CACHE = os.path.join(OUT_DIR, "cache")
OUT = os.path.join(OUT_DIR, "gtex_transcript_expression_grch38.tsv")
EXON_OUT = os.path.join(OUT_DIR, "gtex_exon_expression_grch38.tsv")

API = "https://gtexportal.org/api/v2"
DATASETS = [("gtex_v11", "v47"), ("gtex_v10", "v39"), ("gtex_v8", "v26")]
ITEMS_PER_PAGE = 10000
DELAY = 0.25
RETRIES = 3
TIMEOUT = 60

EXON_HEADER = ["current_gene_symbol", "ensembl_gene_id", "dataset", "gencode_id",
               "exon_id", "exon_number", "tissue_count", "mean", "median", "max",
               "max_tissue", "unit"]

HEADER = ["current_gene_symbol", "hgnc_id", "ensembl_gene_id", "dataset",
          "gencode_version", "gencode_id", "transcript_id", "transcript_base",
          "tissue_count", "mean_tpm", "median_tpm", "max_tpm", "max_tissue"]


def get_json(url):
    last = None
    for attempt in range(RETRIES):
        try:
            req = urllib.request.Request(url, headers={"Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=TIMEOUT) as fh:
                return json.load(fh)
        # OSError covers socket.timeout, which on Python 3.9 is an alias of OSError
        # rather than TimeoutError and so escaped a narrower handler, killing the run.
        except (OSError, urllib.error.HTTPError, json.JSONDecodeError) as exc:
            last = exc
            time.sleep(2 ** attempt)
    print(f"  [WARN] giving up on {url}: {last}", file=sys.stderr)
    return None


def fetch_gene(symbol, ensembl_gene_id, dataset, gencode_version):
    """-> (gencodeId, [transcript-tissue rows]) for one gene in one dataset."""
    # Query by Ensembl gene id when known: symbols drift, gene ids do not.
    query = ensembl_gene_id or symbol
    url = (f"{API}/reference/gene?geneId={urllib.parse.quote(query)}"
           f"&gencodeVersion={gencode_version}&genomeBuild=GRCh38%2Fhg38"
           f"&itemsPerPage=50")
    payload = get_json(url)
    time.sleep(DELAY)
    if not payload or not payload.get("data"):
        return None, []
    candidates = payload["data"]
    exact = [g for g in candidates
             if ensembl_gene_id and g.get("gencodeId", "").split(".")[0] == ensembl_gene_id]
    if not exact:
        exact = [g for g in candidates
                 if (g.get("geneSymbol") or "").upper() == symbol.upper()]
    if not exact:
        return None, []
    gencode_id = exact[0]["gencodeId"]

    url = (f"{API}/expression/medianTranscriptExpression?"
           f"gencodeId={urllib.parse.quote(gencode_id)}&datasetId={dataset}"
           f"&itemsPerPage={ITEMS_PER_PAGE}")
    payload = get_json(url)
    time.sleep(DELAY)
    if not payload:
        return gencode_id, []
    data = payload.get("data", [])
    paging = payload.get("paging_info") or {}
    if (paging.get("numberOfPages") or 0) > 1:
        print(f"  [WARN] {symbol}: {paging['numberOfPages']} pages at "
              f"itemsPerPage={ITEMS_PER_PAGE}; results may be truncated", file=sys.stderr)
    return gencode_id, data


def fetch_exons(gencode_id, dataset):
    """Per-exon medians across tissues for one gene, collapsed to one row per exon."""
    url = (f"{API}/expression/medianExonExpression?"
           f"gencodeId={urllib.parse.quote(gencode_id)}&datasetId={dataset}"
           f"&itemsPerPage={ITEMS_PER_PAGE}")
    payload = get_json(url)
    time.sleep(DELAY)
    if not payload:
        return []
    by_exon = {}
    unit = ""
    for row in payload.get("data", []):
        exon = row.get("exonId")
        if not exon:
            continue
        unit = row.get("unit", unit)
        by_exon.setdefault(exon, []).append(
            (row.get("tissueSiteDetailId", ""), float(row.get("median") or 0.0)))
    out = []
    for exon, pairs in by_exon.items():
        values = [v for _, v in pairs]
        top_tissue, top_value = max(pairs, key=lambda p: p[1])
        # GTEx numbers exons as <gencodeId>_<n>; keep n so they sort in gene order.
        suffix = exon.rsplit("_", 1)[-1]
        out.append({
            "exon_id": exon,
            "exon_number": int(suffix) if suffix.isdigit() else 0,
            "tissue_count": len(values),
            "mean": round(statistics.fmean(values), 4),
            "median": round(statistics.median(values), 4),
            "max": round(top_value, 4),
            "max_tissue": top_tissue,
            "unit": unit,
        })
    out.sort(key=lambda r: r["exon_number"])
    return out


def aggregate(rows):
    """Collapse transcript-tissue medians into one row per transcript."""
    by_transcript = {}
    for row in rows:
        tid = row.get("transcriptId")
        if not tid:
            continue
        by_transcript.setdefault(tid, []).append(
            (row.get("tissueSiteDetailId", ""), float(row.get("median") or 0.0)))
    out = []
    for tid, pairs in by_transcript.items():
        values = [v for _, v in pairs]
        top_tissue, top_value = max(pairs, key=lambda p: p[1])
        out.append({
            "transcript_id": tid,
            "transcript_base": tid.split(".")[0],
            "tissue_count": len(values),
            "mean_tpm": round(statistics.fmean(values), 4),
            "median_tpm": round(statistics.median(values), 4),
            "max_tpm": round(top_value, 4),
            "max_tissue": top_tissue,
        })
    out.sort(key=lambda r: -r["mean_tpm"])
    return out


def cache_path(symbol):
    safe = "".join(c if c.isalnum() or c in "-_." else "_" for c in symbol)
    return os.path.join(CACHE, f"{safe}.json")


def load_universe(limit):
    with open(UNIVERSE, encoding="utf-8") as fh:
        genes = list(csv.DictReader(fh, delimiter="\t"))
    return genes[:limit] if limit else genes


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--limit", type=int, help="only process the first N genes")
    ap.add_argument("--refresh", action="store_true", help="ignore the cache")
    args = ap.parse_args()

    if not os.path.exists(UNIVERSE):
        sys.exit(f"missing {UNIVERSE}; run scripts/build_gene_universe.py first")
    os.makedirs(CACHE, exist_ok=True)

    genes = load_universe(args.limit)
    print(f"gene universe: {len(genes)} genes")
    stats = defaultdict(int)

    for i, gene in enumerate(genes, 1):
        symbol = gene["current_gene_symbol"]
        path = cache_path(symbol)
        if os.path.exists(path) and not args.refresh:
            stats["cached"] += 1
            continue

        record = {"symbol": symbol, "hgnc_id": gene["hgnc_id"],
                  "ensembl_gene_id": gene["ensembl_gene_id"],
                  "dataset": None, "gencode_version": None, "gencode_id": None,
                  "transcripts": []}
        for dataset, gencode_version in DATASETS:
            gencode_id, rows = fetch_gene(symbol, gene["ensembl_gene_id"],
                                          dataset, gencode_version)
            if rows:
                record.update(dataset=dataset, gencode_version=gencode_version,
                              gencode_id=gencode_id, transcripts=aggregate(rows),
                              exons=fetch_exons(gencode_id, dataset))
                stats[dataset] += 1
                break
        else:
            stats["none"] += 1

        # Only cache a successful lookup. A transient network failure previously wrote an
        # empty record, which then counted as a permanent "not in GTEx" on every later run
        # -- 21 genes in one alphabetical block were lost that way after a run was killed.
        if record["transcripts"]:
            with open(path, "w", encoding="utf-8") as fh:
                json.dump(record, fh)
        else:
            print(f"  [miss] {symbol}: no data from any dataset; not cached",
                  file=sys.stderr)
        if i % 25 == 0 or i == len(genes):
            print(f"  {i}/{len(genes)}  {dict(stats)}", flush=True)

    # Rebuild the flat table from the cache so partial runs still produce output.
    rows = []
    for gene in genes:
        path = cache_path(gene["current_gene_symbol"])
        if not os.path.exists(path):
            continue
        with open(path, encoding="utf-8") as fh:
            record = json.load(fh)
        for t in record["transcripts"]:
            rows.append({
                "current_gene_symbol": record["symbol"],
                "hgnc_id": record["hgnc_id"],
                "ensembl_gene_id": record["ensembl_gene_id"],
                "dataset": record["dataset"] or "",
                "gencode_version": record["gencode_version"] or "",
                "gencode_id": record["gencode_id"] or "",
                **t,
            })
    with open(OUT, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=HEADER, delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)

    exon_rows = []
    for gene in genes:
        path = cache_path(gene["current_gene_symbol"])
        if not os.path.exists(path):
            continue
        with open(path, encoding="utf-8") as fh:
            record = json.load(fh)
        for e in record.get("exons", []):
            exon_rows.append({
                "current_gene_symbol": record["symbol"],
                "ensembl_gene_id": record["ensembl_gene_id"],
                "dataset": record["dataset"] or "",
                "gencode_id": record["gencode_id"] or "",
                **e,
            })
    with open(EXON_OUT, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=EXON_HEADER, delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(exon_rows)
    print(f"wrote {os.path.relpath(EXON_OUT, ROOT)}: {len(exon_rows)} exon rows "
          f"for {len({r['current_gene_symbol'] for r in exon_rows})} genes")

    covered = {r["current_gene_symbol"] for r in rows}
    print(f"\nwrote {os.path.relpath(OUT, ROOT)}: {len(rows)} transcript rows "
          f"for {len(covered)} genes")
    print(f"  {dict(stats)}")
    missing = [g["current_gene_symbol"] for g in genes
               if g["current_gene_symbol"] not in covered]
    if missing:
        print(f"  {len(missing)} genes with no GTEx data: {missing[:20]}")


if __name__ == "__main__":
    main()
