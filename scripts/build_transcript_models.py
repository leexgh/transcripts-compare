#!/usr/bin/env python3
"""Pre-step 4: extract exon / UTR / CDS structure for every transcript in scope.

Answers, per transcript: how many exons and where each starts and ends, where the coding
region begins and ends, how long each UTR is and where it sits, and how many codons the
coding sequence spells. Protein sequence is joined in from the prebuilt transcript tables.

Scope differs by source, deliberately:

  Ensembl -- every transcript of every gene in the universe. Replaying the canonical-pick
  rules needs the alternatives that were considered, not just the one that won.

  RefSeq -- only the accessions the isoform lists actually name. RefSeq contributes the
  clinical transcript rather than a candidate pool, so pulling all of its transcripts
  would add bulk without adding decisions.

Two source conventions are normalised here:

  * Ensembl GTF excludes the stop codon from CDS features and ships a separate stop_codon
    feature; RefSeq GFF includes it. Stop codons are folded into the CDS either way, so
    cds_length means the same thing in both and should equal 3 * (protein length + 1).
  * RefSeq GFF names sequences by accession (NC_000001.10); these are mapped back to
    chromosome names so both sources share one coordinate vocabulary.

cds_length is checked against the protein sequence and any disagreement is reported rather
than smoothed over, since a mismatch means the model and the sequence disagree about what
the transcript codes for.

Usage:
  python3 scripts/build_transcript_models.py
  python3 scripts/build_transcript_models.py --assembly GRCh38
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

# Releases to read, primary first. A release only carries the transcript versions that
# were current when it was cut, so an isoform list naming an older version finds no model
# in the primary file. The backfills are consulted ONLY for versions the primary lacks:
# NCBI re-annotated GRCh37.p13 with a later annotation release, so the GCF file carries
# NM_002468.5 while the original p13 release -- which is the one the clinical lists were
# written against -- carries .4. Same assembly throughout; a backfill from the other build
# would put the model in the wrong coordinate space.
ENSEMBL_GTF = {
    "GRCh37": [("Ensembl 87", "Homo_sapiens.GRCh37.87.gtf")],
    "GRCh38": [("Ensembl 111", "Homo_sapiens.GRCh38.111.gtf"),
               ("Ensembl 116", "Homo_sapiens.GRCh38.116.gtf")],
}
REFSEQ_GFF = {
    "GRCh37": [("GRCh37.p13 (current annotation)",
                "GCF_000001405.25_GRCh37.p13_genomic.gff"),
               ("GRCh37.p13 (original)", "ref_GRCh37.p13_top_level.gff3"),
               ("GRCh37.p10", "ref_GRCh37.p10_top_level.gff3")],
    "GRCh38": [("GRCh38.p14", "GCF_000001405.40_GRCh38.p14_genomic.gff"),
               ("GRCh38.p12", "GCF_000001405.38_GRCh38.p12_genomic.gff")],
}
ENSEMBL_GTF = {a: [(label, os.path.join(FILES, "input", n)) for label, n in v]
               for a, v in ENSEMBL_GTF.items()}
REFSEQ_GFF = {a: [(label, os.path.join(FILES, "input", n)) for label, n in v]
              for a, v in REFSEQ_GFF.items()}

PROTEIN_TABLES = {
    ("GRCh37", "ensembl"): ("ensembl_transcripts_grch37.tsv", "ensembl_transcript_id"),
    ("GRCh38", "ensembl"): ("ensembl_transcripts_grch38.tsv", "ensembl_transcript_id"),
    ("GRCh37", "refseq"): ("refseq_transcripts_grch37.tsv", "refseq_transcript_id"),
    ("GRCh38", "refseq"): ("refseq_transcripts_grch38.tsv", "refseq_transcript_id"),
}
# Isoform lists scanned for the RefSeq accessions worth modelling.
REFSEQ_ID_SOURCES = [
    (os.path.join(FILES, "isoform", "clinical", "output",
                  "combined_gene_panels_final.tsv"), None),
    (os.path.join(FILES, "harmonized", "isoform",
                  "isoform_overrides_at_mskcc_grch37.txt"), ["refseq_id"]),
    (os.path.join(FILES, "harmonized", "isoform",
                  "isoform_overrides_at_mskcc_grch38.txt"), ["refseq_id"]),
    (os.path.join(FILES, "harmonized", "isoform", "MANE.GRCh38.v1.2.summary.txt"),
     ["RefSeq_nuc"]),
    (os.path.join(FILES, "annotations", "oncokb", "output", "oncokb_genes_merged.tsv"),
     ["GRCh37 RefSeq", "GRCh38 RefSeq"]),
]

HEADER = ["transcript_id", "transcript_base", "transcript_version", "source", "assembly",
          "gene_symbol", "gene_id", "biotype", "chromosome", "strand",
          "tx_start", "tx_end", "tx_length",
          "cds_start", "cds_end", "cds_length", "codon_count", "protein_length",
          "utr5_length", "utr5_start", "utr5_end",
          "utr3_length", "utr3_start", "utr3_end",
          "exon_count", "exon_starts", "exon_ends", "release"]

GTF_ATTR = re.compile(r'(\S+) "([^"]*)"')
GFF_TRANSCRIPT_FEATURES = {"mRNA", "transcript", "ncRNA", "lnc_RNA", "primary_transcript",
                           "rRNA", "tRNA", "snRNA", "snoRNA", "miRNA", "antisense_RNA",
                           "V_gene_segment", "C_gene_segment", "D_gene_segment",
                           "J_gene_segment"}
NC_TO_CHROM = {**{f"NC_{i:06d}": str(i) for i in range(1, 23)},
               "NC_000023": "X", "NC_000024": "Y", "NC_012920": "MT"}


class Model:
    __slots__ = ("exons", "cds", "gene_symbol", "gene_id", "biotype", "chrom", "strand",
                 "version", "transcript_id")

    def __init__(self):
        self.exons, self.cds = [], []
        self.gene_symbol = self.gene_id = self.biotype = self.chrom = self.strand = ""
        self.version = self.transcript_id = ""


def parse_gtf_attrs(blob):
    return dict(GTF_ATTR.findall(blob))


def parse_gff_attrs(blob):
    out = {}
    for part in blob.rstrip().split(";"):
        if "=" in part:
            k, _, v = part.partition("=")
            out[k] = v
    return out


def merge(intervals):
    """Union of the intervals, overlaps collapsed."""
    out = []
    for start, end in sorted(intervals):
        if out and start <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], end)
        else:
            out.append([start, end])
    return [(s, e) for s, e in out]


def exonic_length(intervals):
    """Bases covered, counting each base once.

    Merged rather than summed: Ensembl normally ships stop_codon as a feature ADJACENT to
    the CDS, but for SRY's GRCh37 transcripts it lies INSIDE the CDS feature. Folding the
    stop codon in and summing then counted those 3 bases twice, inflating cds_length to
    618 against a 615 bp geometry and making a 204 aa protein look like 205.
    """
    return sum(end - start + 1 for start, end in merge(intervals))


def clip(intervals, lo, hi):
    """Exonic sub-intervals within [lo, hi]."""
    out = []
    for start, end in intervals:
        s, e = max(start, lo), min(end, hi)
        if s <= e:
            out.append((s, e))
    return out


def summarise(model):
    """Turn raw exon/CDS intervals into the flat row."""
    exons = sorted(set(model.exons))
    cds = sorted(set(model.cds))
    tx_start, tx_end = exons[0][0], exons[-1][1]
    row = {
        "source": "", "assembly": "",
        "gene_symbol": model.gene_symbol, "gene_id": model.gene_id,
        "biotype": model.biotype, "chromosome": model.chrom, "strand": model.strand,
        "tx_start": tx_start, "tx_end": tx_end, "tx_length": exonic_length(exons),
        "exon_count": len(exons),
        "exon_starts": ",".join(str(s) for s, _ in exons),
        "exon_ends": ",".join(str(e) for _, e in exons),
    }
    if cds:
        cds_start, cds_end = cds[0][0], cds[-1][1]
        before = clip(exons, tx_start, cds_start - 1)
        after = clip(exons, cds_end + 1, tx_end)
        # On the minus strand the 5' end is the high-coordinate side.
        utr5, utr3 = (before, after) if model.strand == "+" else (after, before)
        cds_length = exonic_length(cds)
        row.update({
            "cds_start": cds_start, "cds_end": cds_end, "cds_length": cds_length,
            "codon_count": cds_length // 3,
            "utr5_length": exonic_length(utr5),
            "utr5_start": utr5[0][0] if utr5 else "",
            "utr5_end": utr5[-1][1] if utr5 else "",
            "utr3_length": exonic_length(utr3),
            "utr3_start": utr3[0][0] if utr3 else "",
            "utr3_end": utr3[-1][1] if utr3 else "",
        })
    else:
        row.update({k: "" for k in ("cds_start", "cds_end", "cds_length", "codon_count",
                                    "utr5_length", "utr5_start", "utr5_end",
                                    "utr3_length", "utr3_start", "utr3_end")})
    return row


def scan_ensembl(path, wanted_genes, wanted_versions=None):
    """All transcripts of the wanted genes, or -- for a backfill -- only named versions.

    Ensembl splits the id across transcript_id and transcript_version; they are joined
    here so the id written out is the full ENST00000477973.2, matching RefSeq's form.
    Writing the bare accession made every downstream exact-version lookup miss and then
    "recover" by substituting another version of the same transcript -- which is exactly
    the silent swap this column exists to prevent.
    """
    models = defaultdict(Model)
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.split("\t")
            if len(f) < 9:
                continue
            feature = f[2]
            if feature not in ("exon", "CDS", "stop_codon", "transcript"):
                continue
            attrs = parse_gtf_attrs(f[8])
            tid = attrs.get("transcript_id")
            if not tid:
                continue
            version = attrs.get("transcript_version", "")
            if wanted_versions is not None:
                if f"{tid}.{version}" not in wanted_versions:
                    continue
            elif attrs.get("gene_id", "") not in wanted_genes:
                continue
            m = models[tid]
            start, end = int(f[3]), int(f[4])
            if feature == "transcript":
                m.gene_symbol = attrs.get("gene_name", "")
                m.gene_id = attrs.get("gene_id", "")
                m.biotype = attrs.get("transcript_biotype", "")
                m.chrom = f[0]
                m.strand = f[6]
                m.version = version
                m.transcript_id = f"{tid}.{version}" if version else tid
            elif feature == "exon":
                m.exons.append((start, end))
            else:
                # stop_codon folded in so CDS length matches RefSeq's convention
                m.cds.append((start, end))
    return models


def scan_refseq(path, wanted_transcripts, wanted_versions=None):
    """Only the named accessions, keyed by locus.

    Keyed by the GFF row ID rather than the accession: pseudoautosomal genes are annotated
    once on chrX and once on chrY under the same transcript_id (AKAP17A's NM_005088.3 is
    rna-NM_005088.3 and rna-NM_005088.3-2), and keying by accession merged the two loci
    into a single model with doubled exons and a doubled CDS. Both loci are kept.
    """
    models = defaultdict(Model)
    id_to_parent = {}
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.split("\t")
            if len(f) < 9:
                continue
            feature = f[2]
            if feature not in GFF_TRANSCRIPT_FEATURES and feature not in ("exon", "CDS"):
                continue
            attrs = parse_gff_attrs(f[8])
            chrom = NC_TO_CHROM.get(f[0].split(".")[0])
            if chrom is None:
                continue  # scaffolds and alt loci are out of scope
            if feature in GFF_TRANSCRIPT_FEATURES:
                tid = attrs.get("transcript_id", "")
                if wanted_versions is not None:
                    if tid not in wanted_versions:
                        continue
                elif tid.split(".")[0] not in wanted_transcripts:
                    continue
                row_id = attrs.get("ID", "")
                id_to_parent[row_id] = row_id
                m = models[row_id]
                m.transcript_id = tid
                m.gene_symbol = attrs.get("gene", "")
                m.gene_id = attrs.get("Dbxref", "")
                m.biotype = attrs.get("gbkey", "") or feature
                m.chrom = chrom
                m.strand = f[6]
                _, _, ver = tid.partition(".")
                m.version = ver
            else:
                key = id_to_parent.get(attrs.get("Parent", ""))
                if not key:
                    continue
                start, end = int(f[3]), int(f[4])
                if feature == "exon":
                    models[key].exons.append((start, end))
                else:
                    models[key].cds.append((start, end))
    return models


def load_protein_lengths(assembly, source):
    name, id_col = PROTEIN_TABLES[(assembly, source)]
    path = os.path.join(OUT_DIR, name)
    lengths = {}
    if not os.path.exists(path):
        print(f"  [WARN] missing {path}; protein lengths unavailable", file=sys.stderr)
        return lengths

    paths = [(path, id_col)]
    if source == "refseq":
        # Versions no release carries were fetched from NCBI; without them a backfilled
        # model has no protein to check against.
        paths.append((os.path.join(FILES, "annotations", "refseq_archive",
                                   "archived_refseq_proteins.tsv"),
                      "refseq_transcript_id"))
    for table, column in paths:
        if not os.path.exists(table):
            continue
        with open(table, encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                # Keyed by the full versioned id: NM_002468.4 is 309 aa and .5 is 296 aa,
                # so collapsing them compares a model against the wrong protein.
                lengths.setdefault(row[column], len(row["protein_sequence"] or ""))
    return lengths


def collect_refseq_ids(universe_genes):
    """RefSeq accessions named by the isoform lists, restricted to the gene universe.

    Without the restriction the MANE summary alone contributes all ~19k human RefSeq
    transcripts, which would be modelled for no reason.
    """
    wanted = set()
    for path, columns in REFSEQ_ID_SOURCES:
        if not os.path.exists(path):
            print(f"  [WARN] missing {path}", file=sys.stderr)
            continue
        with open(path, encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        cols = columns or [c for c in rows[0] if c.endswith("_refseq")]
        has_symbol = "current_gene_symbol" in rows[0]
        for row in rows:
            if has_symbol and row["current_gene_symbol"] not in universe_genes:
                continue
            for c in cols:
                for token in re.split(r"[;,|\s]+", (row.get(c) or "")):
                    token = token.rstrip("*!")
                    if re.match(r"^[NX][MR]_\d+", token):
                        wanted.add(token.split(".")[0])
    return wanted


# Files scanned for the exact transcript versions an isoform list names, tagged with the
# assembly the list is written against. The tag matters: nearly every gene is annotated on
# both builds at different versions, so an untagged scan reports a GRCh38 list's version as
# "missing from GRCh37" for ~1,000 transcripts that were never meant to be there.
# "ANY" is for lists that name a version without committing to a build.
PANEL_FILE = os.path.join(FILES, "isoform", "clinical", "output",
                          "combined_gene_panels_final.tsv")
HARM_ISO = os.path.join(FILES, "harmonized", "isoform")
VERSION_SOURCES = [
    # (path, assembly, columns or None for "every transcript-shaped column")
    (PANEL_FILE, "GRCh38", ["forte_h38_refseq", "forte_h38_ensembl"]),
    (PANEL_FILE, "GRCh37", ["clinical_refseq", "lv7_dmp_isoform_refseq",
                            "lv7_dmp_isoform_ensembl", "access_heme_refseq",
                            "access_heme_ensembl", "access_heme_v1_variants_refseq",
                            "access_heme_v2_variants_refseq", "access_v2_refseq",
                            "msk_access_refseq", "germline_outside_protein_refseq",
                            "forte_h19_refseq", "forte_h19_ensembl"]),
    (os.path.join(HARM_ISO, "isoform_overrides_at_mskcc_grch37.txt"), "GRCh37",
     ["refseq_id", "enst_id"]),
    (os.path.join(HARM_ISO, "isoform_overrides_at_mskcc_grch38.txt"), "GRCh38",
     ["refseq_id", "enst_id"]),
    (os.path.join(HARM_ISO, "clinical", "dmp_isoform_merged_overrides.txt"), "GRCh37",
     ["dmp_refseq_id"]),
    (os.path.join(HARM_ISO, "MANE.GRCh38.v1.2.summary.txt"), "GRCh38",
     ["RefSeq_nuc", "Ensembl_nuc"]),
    (os.path.join(FILES, "annotations", "oncokb", "output", "oncokb_genes_merged.tsv"),
     "GRCh37", ["GRCh37 Isoform", "GRCh37 RefSeq"]),
    (os.path.join(FILES, "annotations", "oncokb", "output", "oncokb_genes_merged.tsv"),
     "GRCh38", ["GRCh38 Isoform", "GRCh38 RefSeq"]),
]
# Genome Nexus keeps the accession and its version in adjacent columns.
GENOME_NEXUS = [
    (os.path.join(HARM_ISO, f"genome_nexus_canonical_transcripts_per_hgnc_{b}.txt"), a)
    for b, a in (("grch37", "GRCh37"), ("grch38", "GRCh38"))
]
VERSIONED_ID = re.compile(r"^(?:ENST\d+|[NX][MR]_\d+)\.\d+$")


def collect_referenced_versions(universe_genes):
    """Exact transcript versions the isoform lists name, split by assembly.

    A release only holds the versions current when it was cut, so this is what decides
    whether a backfill release has to be read at all, and which versions no release here
    can supply.
    """
    wanted = {"GRCh37": set(), "GRCh38": set()}
    for path, assembly, columns in VERSION_SOURCES:
        if not os.path.exists(path):
            print(f"  [WARN] missing {path}", file=sys.stderr)
            continue
        with open(path, encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        if not rows:
            continue
        has_symbol = "current_gene_symbol" in rows[0]
        for row in rows:
            if has_symbol and row["current_gene_symbol"] not in universe_genes:
                continue
            for c in columns:
                for token in re.split(r"[;,|\s]+", (row.get(c) or "")):
                    token = token.rstrip("*!")
                    if VERSIONED_ID.match(token):
                        wanted[assembly].add(token)
    for path, assembly in GENOME_NEXUS:
        if not os.path.exists(path):
            continue
        with open(path, encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        if not rows:
            continue
        pairs = [(c, f"{c}_version") for c in rows[0]
                 if c.endswith("_transcript") and f"{c}_version" in rows[0]]
        for row in rows:
            if (row.get("hgnc_symbol") or "") not in universe_genes:
                continue
            for id_col, ver_col in pairs:
                tid = (row.get(id_col) or "").strip()
                version = (row.get(ver_col) or "").strip()
                if tid.startswith("ENST") and version.isdigit():
                    wanted[assembly].add(f"{tid}.{version}")
    return wanted


def releases_primary(source, assembly):
    table = ENSEMBL_GTF if source == "ensembl" else REFSEQ_GFF
    return table[assembly][0][0]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--assembly", choices=["GRCh37", "GRCh38"],
                    help="only build this assembly")
    args = ap.parse_args()

    if not os.path.exists(UNIVERSE):
        sys.exit(f"missing {UNIVERSE}; run scripts/build_gene_universe.py first")
    with open(UNIVERSE, encoding="utf-8") as fh:
        universe = list(csv.DictReader(fh, delimiter="\t"))
    wanted_genes = {r["ensembl_gene_id"] for r in universe if r["ensembl_gene_id"]}
    universe_genes = {r["current_gene_symbol"] for r in universe}
    wanted_refseq = collect_refseq_ids(universe_genes)
    versions_by_assembly = collect_referenced_versions(universe_genes)
    print(f"scope: {len(wanted_genes)} Ensembl genes, "
          f"{len(wanted_refseq)} RefSeq accessions, exact versions named by a list: "
          + ", ".join(f"{a} {len(v)}" for a, v in sorted(versions_by_assembly.items())))

    assemblies = [args.assembly] if args.assembly else ["GRCh37", "GRCh38"]
    for assembly in assemblies:
        rows, mismatches = [], []
        wanted_versions = versions_by_assembly[assembly]

        def take(models, source, release, seen):
            """Flatten scanned models into rows, skipping versions already modelled."""
            lengths = load_protein_lengths(assembly, source)
            # Added after the scan, not during it: pseudoautosomal transcripts are
            # annotated once on chrX and once on chrY under one accession, and both loci
            # are wanted. Deduping is only to stop a backfill re-adding what the primary
            # release already gave.
            added_ids, added = set(), 0
            for key, model in models.items():
                if not model.exons:
                    continue
                tid = model.transcript_id or key
                base, _, version = tid.partition(".")
                version = version or model.version
                full = f"{base}.{version}" if version else base
                if full in seen:
                    continue
                added_ids.add(full)
                row = summarise(model)
                row.update({"transcript_id": full, "transcript_base": base,
                            "transcript_version": version, "source": source,
                            "assembly": assembly, "release": release})
                protein_length = lengths.get(full)
                row["protein_length"] = protein_length if protein_length is not None else ""
                if protein_length and row["cds_length"]:
                    # CDS covers the stop codon, so it should be 3 * (aa + 1).
                    if row["cds_length"] != 3 * (protein_length + 1):
                        mismatches.append((full, row["cds_length"], protein_length))
                rows.append(row)
                added += 1
            seen.update(added_ids)
            return added

        for source, scanner, releases, wanted in (
                ("ensembl", scan_ensembl, ENSEMBL_GTF[assembly], wanted_genes),
                ("refseq", scan_refseq, REFSEQ_GFF[assembly], wanted_refseq)):
            seen = set()
            prefix = "ENST" if source == "ensembl" else None
            for position, (release, path) in enumerate(releases):
                if not os.path.exists(path):
                    level = "ERROR" if position == 0 else "note"
                    print(f"  [{level}] missing {path}",
                          file=sys.stderr if position == 0 else sys.stdout)
                    continue
                if position == 0:
                    print(f"  scanning {assembly} {source}: {release} "
                          f"({os.path.basename(path)}) …", flush=True)
                    models = scanner(path, wanted)
                else:
                    # Backfill: only the versions a list named and the primary lacks.
                    outstanding = {v for v in wanted_versions - seen
                                   if (v.startswith("ENST") if prefix
                                       else not v.startswith("ENST"))}
                    if not outstanding:
                        continue
                    print(f"  backfilling {assembly} {source} from {release}: "
                          f"{len(outstanding)} version(s) not in the primary release …",
                          flush=True)
                    models = scanner(path, wanted, wanted_versions=outstanding)
                added = take(models, source, release, seen)
                print(f"    {added} transcripts")

        modelled_ids = {r["transcript_id"] for r in rows}
        still_missing = sorted(v for v in wanted_versions if v not in modelled_ids)

        rows.sort(key=lambda r: (r["gene_symbol"], r["source"], r["transcript_id"]))
        out = os.path.join(OUT_DIR, f"transcript_models_{assembly.lower()}.tsv")
        with open(out, "w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=HEADER, delimiter="\t",
                                    lineterminator="\n", extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows)
        coding = sum(1 for r in rows if r["cds_length"])
        backfilled = sum(1 for r in rows if r["release"] != releases_primary(r["source"],
                                                                            assembly))
        print(f"  wrote {os.path.relpath(out, ROOT)}: {len(rows)} transcripts "
              f"({coding} coding, {backfilled} from a backfill release)")
        if still_missing:
            # Not a failure: a GRCh38 list naming a version that only ever existed on
            # GRCh37 has no model to find, and saying so is the point.
            print(f"  [note] {len(still_missing)} version(s) named by a {assembly} "
                  f"list that no {assembly} release here carries:")
            print("           " + ", ".join(still_missing[:20])
                  + (" …" if len(still_missing) > 20 else ""))
        if mismatches:
            # Categorised, because the bulk are expected: Ensembl carries many fragment
            # transcripts whose CDS is explicitly incomplete. Only the last category means
            # the genomic annotation and the transcript record genuinely disagree.
            partial = [m for m in mismatches if m[1] % 3]
            no_stop = [m for m in mismatches if m[1] % 3 == 0 and m[1] == 3 * m[2]]
            disagree = [m for m in mismatches
                        if m[1] % 3 == 0 and m[1] != 3 * m[2]]
            print(f"  [note] {len(mismatches)} transcripts where cds_length != "
                  f"3*(protein+1):")
            print(f"           {len(partial)} partial CDS (length not a multiple of 3)")
            print(f"           {len(no_stop)} no stop codon annotated")
            print(f"           {len(disagree)} genomic annotation disagrees with the "
                  f"transcript's protein record")
            for tid, cds, aa in disagree[:8]:
                print(f"             {tid:<18} cds={cds} implies {cds // 3 - 1}aa, "
                      f"record says {aa}aa")


if __name__ == "__main__":
    main()
