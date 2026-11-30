#!/usr/bin/env python3
"""Map the coordinate-based annotations onto the transcripts in scope.

ClinVar ships 4.3M variants genome-wide with no gene column, and the baitset is a 16MB
probe BED. Neither is usable per-gene as shipped, so both are reduced here to the loci the
universe actually covers and then summarised per transcript.

Produces, per assembly:
  clinvar_in_scope_<assembly>.tsv      variants overlapping a transcript, with the gene(s)
                                      and significance class
  transcript_annotation_summary_<assembly>.tsv
                                      per transcript: ClinVar counts by class inside the
                                      coding exons, inside the UTRs and in introns, plus
                                      baitset exon coverage (GRCh38 only)

Significance is collapsed to the classes the visualiser colours by. ClinVar's clnsig field
mixes delimiters and conflicting assertions, so anything containing "pathogenic" without a
"benign" counterpart is counted as pathogenic-side, and conflicting entries are kept as
their own class rather than silently promoted.

The baitset is GRCh38 only, so coverage is reported for GRCh38 transcripts and left blank
for GRCh37 ones rather than lifted over -- by agreement, exon coverage is answered on the
assembly the probes were designed against.

The supplied BED lists PROBES, not targets: 415,115 uniform 120bp probes spaced roughly
210bp apart, so their footprints do not tile the region they capture. Scoring exon bases
strictly under a footprint therefore understates coverage badly (single-exon genes land
near 65%). Since hybridisation capture pulls in fragments reaching past each probe, two
numbers are reported and neither is presented as the truth:

  baitset_strict_*  exon bases directly under a probe footprint -- a hard lower bound
  baitset_padded_*  probes extended by PROBE_PADDING bp each side, modelling capture reach

The inter-probe gap distribution is smooth rather than bimodal, so no gap-merge threshold
cleanly separates within-target from between-target gaps; the padding is an assumption, not
a measurement. The exact answer needs IDT's xgen-exome-hyb-panel-v2-TARGETS-hg38.bed, which
is not in this repo -- drop it in and coverage becomes exact.

Usage:
  python3 scripts/build_annotation_overlays.py
  python3 scripts/build_annotation_overlays.py --assembly GRCh38
"""
from __future__ import annotations

import argparse
import bisect
import csv
import os
import sys
from collections import defaultdict

csv.field_size_limit(10_000_000)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FILES = os.path.join(ROOT, "files")
OUT_DIR = os.path.join(FILES, "output")

CLINVAR = {
    "GRCh37": os.path.join(FILES, "annotations", "clinvar", "clinvar_grch37.txt"),
    "GRCh38": os.path.join(FILES, "annotations", "clinvar", "clinvar_grch38.txt"),
}
BAITSET = os.path.join(FILES, "input", "xgen-exome-hyb-panel-v2-probes-hg38.bed")
GERMLINE = os.path.join(FILES, "annotations", "germline_intronic_variants", "output",
                        "germline_intronic_variants_merged.tsv")

# Pad the searched window so splice-region and near-exon variants are not dropped.
FLANK = 50
# Capture reach assumed each side of a probe, chosen from the data rather than convention.
# Sweeping the padding over the 882 canonical picks shows the coverage curve saturating
# hard at 50bp and then flattening:
#
#     pad      median   picks at 100%
#       0      0.9506              59
#      25      1.0000             513
#      50      1.0000             861     <- knee
#      75      1.0000             863
#     100      1.0000             863
#     250      1.0000             874
#
# 50bp is also the mechanically right number: probes are 120bp on a ~210bp pitch, leaving
# designed gaps near 90bp, which two neighbours padded 50bp each close exactly. Going
# further buys 13 more genes out of 882 while crediting coverage up to 250bp into introns,
# so it would hide real gaps rather than reveal them.
PROBE_PADDING = 50
# Above this exon length a probe at one end cannot reach the other, so partial footprint
# coverage reflects a real capture gap rather than probe spacing. Set at roughly twice the
# capture reach assumed above.
LARGE_EXON = 500
# Only count a large exon's gap when enough sequence is actually untiled to matter --
# 200 bases is ~67 codons. Below that the gap is probe spacing, which capture reach closes.
UNTILED_BASES = 200

PATHOGENIC = "pathogenic"
LIKELY_PATHOGENIC = "likely_pathogenic"
BENIGN = "benign"
LIKELY_BENIGN = "likely_benign"
VUS = "uncertain"
CONFLICTING = "conflicting"
OTHER = "other"
CLASSES = [PATHOGENIC, LIKELY_PATHOGENIC, CONFLICTING, VUS, LIKELY_BENIGN, BENIGN, OTHER]


def classify(clnsig, clnsigconf):
    """Collapse ClinVar's significance text into one display class."""
    s = (clnsig or "").strip().lower().replace("/", ",").replace("|", ",")
    parts = {p.strip().replace(" ", "_") for p in s.split(",") if p.strip()}
    if not parts:
        return OTHER
    if any("conflicting" in p for p in parts):
        # Keep conflicting separate; promoting it to pathogenic would overstate the call.
        return CONFLICTING
    has_path = any(p == "pathogenic" for p in parts)
    has_likely_path = any(p == "likely_pathogenic" for p in parts)
    has_benign = any(p == "benign" for p in parts)
    has_likely_benign = any(p == "likely_benign" for p in parts)
    if has_path and not (has_benign or has_likely_benign):
        return PATHOGENIC
    if has_likely_path and not (has_benign or has_likely_benign):
        return LIKELY_PATHOGENIC
    if has_path or has_likely_path:
        return CONFLICTING
    if has_benign:
        return BENIGN
    if has_likely_benign:
        return LIKELY_BENIGN
    if any("uncertain" in p for p in parts):
        return VUS
    return OTHER


class IntervalIndex:
    """Per-chromosome sorted intervals with payloads, queried by point."""

    def __init__(self):
        self._by_chrom = defaultdict(list)
        self._starts = {}

    def add(self, chrom, start, end, payload):
        self._by_chrom[chrom].append((start, end, payload))

    def finalise(self):
        for chrom, items in self._by_chrom.items():
            items.sort(key=lambda t: t[0])
            self._starts[chrom] = [t[0] for t in items]
        # Longest interval per chromosome bounds how far back a query must look.
        self._max_span = {c: max((e - s for s, e, _ in items), default=0)
                          for c, items in self._by_chrom.items()}

    def hits(self, chrom, position):
        items = self._by_chrom.get(chrom)
        if not items:
            return []
        starts = self._starts[chrom]
        lo = bisect.bisect_left(starts, position - self._max_span[chrom] - 1)
        hi = bisect.bisect_right(starts, position)
        return [payload for start, end, payload in items[lo:hi]
                if start <= position <= end]


def load_models(assembly):
    path = os.path.join(OUT_DIR, f"transcript_models_{assembly.lower()}.tsv")
    if not os.path.exists(path):
        sys.exit(f"missing {path}; run scripts/build_transcript_models.py first")
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def exon_intervals(row):
    starts = [int(x) for x in row["exon_starts"].split(",") if x]
    ends = [int(x) for x in row["exon_ends"].split(",") if x]
    return list(zip(starts, ends))


def build_gene_windows(models):
    """One padded search window per gene locus, so ClinVar is scanned once."""
    spans = defaultdict(lambda: defaultdict(lambda: [None, None]))
    for row in models:
        gene, chrom = row["gene_symbol"], row["chromosome"]
        if not gene or not chrom:
            continue
        span = spans[chrom][gene]
        start, end = int(row["tx_start"]), int(row["tx_end"])
        span[0] = start if span[0] is None else min(span[0], start)
        span[1] = end if span[1] is None else max(span[1], end)
    index = IntervalIndex()
    count = 0
    for chrom, genes in spans.items():
        for gene, (start, end) in genes.items():
            index.add(chrom, start - FLANK, end + FLANK, gene)
            count += 1
    index.finalise()
    return index, count


def scan_clinvar(path, windows):
    """Variants falling inside any gene window, with their class."""
    kept = []
    total = 0
    with open(path, encoding="utf-8") as fh:
        reader = csv.reader(fh, delimiter="\t")
        next(reader, None)
        for fields in reader:
            total += 1
            if len(fields) < 7:
                continue
            chrom = fields[0]
            try:
                start = int(fields[1])
                end = int(fields[2])
            except ValueError:
                continue
            genes = windows.hits(chrom, start)
            if not genes:
                continue
            kept.append({
                "chromosome": chrom, "start_position": start, "end_position": end,
                "reference_allele": fields[3], "alternate_allele": fields[4],
                "clinvar_id": fields[5], "clnsig": fields[6],
                "clnsigconf": fields[7] if len(fields) > 7 else "",
                "significance_class": classify(fields[6],
                                               fields[7] if len(fields) > 7 else ""),
                "genes": ",".join(sorted(set(genes))),
            })
    return kept, total


def load_baitset(padding=0):
    if not os.path.exists(BAITSET):
        print(f"  [WARN] missing {BAITSET}; baitset coverage unavailable", file=sys.stderr)
        return None
    by_chrom = defaultdict(list)
    with open(BAITSET, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(("track", "browser", "#")):
                continue
            f = line.split("\t")
            if len(f) < 3:
                continue
            chrom = f[0][3:] if f[0].startswith("chr") else f[0]
            # BED is half-open and 0-based; convert to inclusive 1-based.
            by_chrom[chrom].append((int(f[1]) + 1 - padding, int(f[2]) + padding))
    merged = {}
    for chrom, items in by_chrom.items():
        items.sort()
        out = []
        for start, end in items:
            if out and start <= out[-1][1] + 1:
                out[-1] = (out[-1][0], max(out[-1][1], end))
            else:
                out.append((start, end))
        merged[chrom] = out
    print(f"  baitset (padding {padding}bp): "
          f"{sum(len(v) for v in merged.values())} merged intervals")
    return merged


def covered_bases(baits, chrom, start, end):
    items = baits.get(chrom)
    if not items:
        return 0
    starts = [s for s, _ in items]
    i = bisect.bisect_right(starts, end)
    total = 0
    for s, e in reversed(items[:i]):
        if e < start:
            break
        total += max(0, min(e, end) - max(s, start) + 1)
    return total


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--assembly", choices=["GRCh37", "GRCh38"])
    args = ap.parse_args()

    baits_strict = load_baitset(0)
    baits_padded = load_baitset(PROBE_PADDING)
    germline = defaultdict(list)
    if os.path.exists(GERMLINE):
        with open(GERMLINE, encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row["start_position"]:
                    germline[row["chromosome"]].append(int(row["start_position"]))

    for assembly in ([args.assembly] if args.assembly else ["GRCh37", "GRCh38"]):
        print(f"\n=== {assembly} ===")
        models = load_models(assembly)
        windows, gene_count = build_gene_windows(models)
        print(f"  {len(models)} transcripts across {gene_count} gene loci")

        variants, total = scan_clinvar(CLINVAR[assembly], windows)
        print(f"  ClinVar: {len(variants)} of {total} variants fall in scope")
        out = os.path.join(OUT_DIR, f"clinvar_in_scope_{assembly.lower()}.tsv")
        with open(out, "w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(variants[0]), delimiter="\t",
                                    lineterminator="\n")
            writer.writeheader()
            writer.writerows(variants)
        print(f"    wrote {os.path.relpath(out, ROOT)}")
        by_class = defaultdict(int)
        for v in variants:
            by_class[v["significance_class"]] += 1
        print("    " + " | ".join(f"{c}={by_class[c]}" for c in CLASSES if by_class[c]))

        summary = []
        for row in models:
            chrom = row["chromosome"]
            exons = exon_intervals(row)
            if not exons:
                continue
            cds_start = int(row["cds_start"]) if row["cds_start"] else None
            cds_end = int(row["cds_end"]) if row["cds_end"] else None
            counts = {f"clinvar_{c}_coding": 0 for c in CLASSES}
            counts.update({f"clinvar_{c}_utr": 0 for c in CLASSES})
            counts.update({f"clinvar_{c}_intron": 0 for c in CLASSES})
            tx_start, tx_end = int(row["tx_start"]), int(row["tx_end"])
            summary.append((row, exons, cds_start, cds_end, counts, tx_start, tx_end))

        # Counting pass: iterate variants once per chromosome instead of per transcript.
        tx_index = IntervalIndex()
        for i, (row, exons, *_rest) in enumerate(summary):
            tx_index.add(row["chromosome"], int(row["tx_start"]), int(row["tx_end"]), i)
        tx_index.finalise()
        for v in variants:
            for i in tx_index.hits(v["chromosome"], v["start_position"]):
                row, exons, cds_start, cds_end, counts, tx_start, tx_end = summary[i]
                pos = v["start_position"]
                in_exon = any(s <= pos <= e for s, e in exons)
                cls = v["significance_class"]
                if not in_exon:
                    counts[f"clinvar_{cls}_intron"] += 1
                elif cds_start is not None and cds_start <= pos <= cds_end:
                    counts[f"clinvar_{cls}_coding"] += 1
                else:
                    counts[f"clinvar_{cls}_utr"] += 1

        rows_out = []
        for row, exons, cds_start, cds_end, counts, tx_start, tx_end in summary:
            chrom = row["chromosome"]
            entry = {
                "transcript_id": row["transcript_id"],
                "transcript_base": row["transcript_base"],
                "source": row["source"], "assembly": assembly,
                "gene_symbol": row["gene_symbol"], "chromosome": chrom,
                "exon_count": row["exon_count"],
            }
            entry.update(counts)
            entry["clinvar_path_lp_coding"] = (counts[f"clinvar_{PATHOGENIC}_coding"]
                                              + counts[f"clinvar_{LIKELY_PATHOGENIC}_coding"])
            entry["clinvar_path_lp_total"] = sum(
                counts[f"clinvar_{c}_{region}"]
                for c in (PATHOGENIC, LIKELY_PATHOGENIC)
                for region in ("coding", "utr", "intron"))
            entry["germline_intronic_in_span"] = sum(
                1 for p in germline.get(chrom, [])
                if tx_start <= p <= tx_end) if assembly == "GRCh37" else ""

            if baits_strict is not None and assembly == "GRCh38":
                coding = [(max(s, cds_start), min(e, cds_end)) for s, e in exons
                          if cds_start is not None and max(s, cds_start) <= min(e, cds_end)]
                target = coding or exons
                total_bases = sum(e - s + 1 for s, e in target)
                entry["baitset_target_bases"] = total_bases
                for label, baits in (("strict", baits_strict), ("padded", baits_padded)):
                    covered = sum(covered_bases(baits, chrom, s, e) for s, e in target)
                    uncovered = sum(1 for s, e in target
                                    if covered_bases(baits, chrom, s, e) < (e - s + 1))
                    entry[f"baitset_{label}_covered_bases"] = covered
                    entry[f"baitset_{label}_covered_fraction"] = (
                        round(covered / total_bases, 4) if total_bases else "")
                    entry[f"baitset_{label}_exons_not_fully_covered"] = uncovered
                    entry[f"baitset_{label}_fully_covered"] = (
                        "TRUE" if total_bases and covered == total_bases else "FALSE")
                # The question that actually matters per exon: is it targeted at all?
                # For an exon shorter than roughly twice the capture reach, any probe
                # overlap means the whole exon is pulled down, so partial footprint
                # coverage is an artefact. That stops being true for large exons, where
                # the untiled middle is genuinely not captured -- hence the second count.
                missed, big_partial = 0, 0
                for s, e in target:
                    length = e - s + 1
                    c = covered_bases(baits_strict, chrom, s, e)
                    if c == 0:
                        missed += 1
                    elif length > LARGE_EXON and (length - c) > UNTILED_BASES:
                        big_partial += 1
                entry["baitset_exons_untargeted"] = missed
                entry["baitset_large_exons_partial"] = big_partial
            else:
                entry["baitset_target_bases"] = ""
                entry["baitset_exons_untargeted"] = ""
                entry["baitset_large_exons_partial"] = ""
                for label in ("strict", "padded"):
                    for c in ("covered_bases", "covered_fraction",
                              "exons_not_fully_covered", "fully_covered"):
                        entry[f"baitset_{label}_{c}"] = ""
            rows_out.append(entry)

        rows_out.sort(key=lambda r: (r["gene_symbol"], r["source"], r["transcript_id"]))
        out = os.path.join(OUT_DIR,
                           f"transcript_annotation_summary_{assembly.lower()}.tsv")
        with open(out, "w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(rows_out[0]), delimiter="\t",
                                    lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows_out)
        print(f"  wrote {os.path.relpath(out, ROOT)} ({len(rows_out)} transcripts)")
        if assembly == "GRCh38" and baits_strict is not None:
            for label in ("strict", "padded"):
                full = sum(1 for r in rows_out
                           if r[f"baitset_{label}_fully_covered"] == "TRUE")
                print(f"    baitset ({label}) fully covers the coding exons of "
                      f"{full}/{len(rows_out)} GRCh38 transcripts")
            untargeted = sum(1 for r in rows_out
                             if str(r["baitset_exons_untargeted"] or "0") != "0")
            bigpart = sum(1 for r in rows_out
                          if str(r["baitset_large_exons_partial"] or "0") != "0")
            print(f"    transcripts with an exon no probe touches at all: {untargeted}")
            print(f"    transcripts with a >{LARGE_EXON}bp exon missing >{UNTILED_BASES}bp "
                  f"of tiling: {bigpart}")


if __name__ == "__main__":
    main()
