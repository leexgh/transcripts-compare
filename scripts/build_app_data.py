#!/usr/bin/env python3
"""Build the data bundle the transcript visualiser loads.

Replaces the single 31MB gene_data.json with a slim index plus one shard per gene, so the
table loads immediately and a gene page fetches only its own annotations.

  public/data/v2/index.json          one row per gene: identity, the transcript each
                                     isoform list picks, annotation counts, curated note,
                                     and the protein diff for every transcript pair that
                                     co-occurs in that gene
  public/data/v2/genes/<GENE>.json   exon/UTR/CDS models, OncoKB and hotspot and ClinVar
                                     and germline-intronic annotations, baitset intervals,
                                     GTEx, and the canonical-pick evidence

Protein diffs are precomputed per gene rather than in the browser: any pair of the ~16
isoform lists can be selected, and aligning hundreds of genes on demand to sort the table
by "most different" would stall the UI. A gene carries at most a couple of dozen distinct
transcripts, so the pairwise set stays small.

GRCh37 transcripts additionally carry their exon boundaries lifted to GRCh38 so both
assemblies can share one genomic axis. Boundaries that fail to lift are flagged rather than
dropped, because a transcript that will not lift is itself worth seeing.

Usage:
  python3 scripts/build_app_data.py
  python3 scripts/build_app_data.py --genes BRAF,TP53   # quick subset while developing
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import shutil
import sys
from collections import defaultdict
from difflib import SequenceMatcher

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_liftover import LiftOver  # noqa: E402

csv.field_size_limit(10_000_000)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FILES = os.path.join(ROOT, "files")
OUT_DIR = os.path.join(FILES, "output")
HARM = os.path.join(FILES, "harmonized")
APP = os.path.join(ROOT, "public", "data", "v2")

PANEL = os.path.join(FILES, "isoform", "clinical", "output",
                     "combined_gene_panels_final.tsv")
UNIVERSE = os.path.join(OUT_DIR, "gene_universe.tsv")
AUDIT = os.path.join(OUT_DIR, "canonical_pick_audit_grch38.tsv")
ONCOKB_PRESERVATION = os.path.join(OUT_DIR, "oncokb_preservation_grch38.tsv")
RETIRED = os.path.join(OUT_DIR, "retired_transcripts.tsv")
ONCOKB_GENES = os.path.join(FILES, "annotations", "oncokb", "output",
                            "oncokb_genes_merged.tsv")
ONCOKB_VARIANTS = os.path.join(FILES, "annotations", "oncokb", "output",
                               "oncokb_variants_merged.tsv")
GERMLINE = os.path.join(FILES, "annotations", "germline_intronic_variants", "output",
                        "germline_intronic_variants_merged.tsv")
GTEX = os.path.join(FILES, "annotations", "gtex",
                    "gtex_transcript_expression_grch38.tsv")
BAITSET = os.path.join(FILES, "input", "xgen-exome-hyb-panel-v2-probes-hg38.bed")
# Must match build_annotation_overlays.PROBE_PADDING; see that module for why 50.
PROBE_PADDING = 50

# key, label, assembly, source file kind. Order is the dropdown order.
LISTS = [
    ("mskcc_isoform_grch38", "MSKCC isoform (GRCh38)", "GRCh38"),
    ("lv7_dmp_isoform", "lv7 DMP isoform (clinical)", "GRCh37"),
    ("mane_select", "MANE Select", "GRCh38"),
    ("mane_plus_clinical", "MANE Plus Clinical", "GRCh38"),
    ("mskcc_isoform_grch37", "MSKCC isoform (GRCh37)", "GRCh37"),
    ("genome_nexus_grch38", "Genome Nexus (GRCh38)", "GRCh38"),
    ("genome_nexus_grch37", "Genome Nexus (GRCh37)", "GRCh37"),
    ("clinical_refseq", "Clinical RefSeq", "GRCh37"),
    ("access_heme", "ACCESS Heme", "GRCh37"),
    ("access_heme_v1_variants", "ACCESS Heme v1 variants", "GRCh37"),
    ("access_heme_v2_variants", "ACCESS Heme v2 variants", "GRCh37"),
    ("access_v2", "ACCESS v2", "GRCh37"),
    ("msk_access", "MSK-ACCESS", "GRCh37"),
    ("germline_outside_protein", "Germline outside-protein", "GRCh37"),
    ("forte_h19", "FORTE (GRCh37)", "GRCh37"),
    ("forte_h38", "FORTE (GRCh38)", "GRCh38"),
]
# panel column -> (list key, which slot)
PANEL_COLUMNS = {
    "clinical_refseq": ("clinical_refseq", "refseq"),
    "lv7_dmp_isoform_ensembl": ("lv7_dmp_isoform", "ensembl"),
    "lv7_dmp_isoform_refseq": ("lv7_dmp_isoform", "refseq"),
    "access_heme_refseq": ("access_heme", "refseq"),
    "access_heme_ensembl": ("access_heme", "ensembl"),
    "access_heme_v1_variants_refseq": ("access_heme_v1_variants", "refseq"),
    "access_heme_v2_variants_refseq": ("access_heme_v2_variants", "refseq"),
    "access_v2_refseq": ("access_v2", "refseq"),
    "msk_access_refseq": ("msk_access", "refseq"),
    "germline_outside_protein_refseq": ("germline_outside_protein", "refseq"),
    "forte_h19_refseq": ("forte_h19", "refseq"),
    "forte_h19_ensembl": ("forte_h19", "ensembl"),
    "forte_h38_refseq": ("forte_h38", "refseq"),
    "forte_h38_ensembl": ("forte_h38", "ensembl"),
}

PROTEIN_RE = re.compile(r"^[A-Z*]?(\d+)")

# Retired / mis-assembled transcript ids come from scripts/find_retired_transcripts.py,
# which scans every list rather than relying on a hand-kept set.


def read_tsv(path, required=True):
    if not os.path.exists(path):
        if required:
            sys.exit(f"missing {path}")
        print(f"  [WARN] missing {path}", file=sys.stderr)
        return []
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_proteins(name, id_col):
    path = os.path.join(OUT_DIR, name)
    seqs = {}
    if not os.path.exists(path):
        return seqs
    with open(path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            seqs[row[id_col].split(".")[0]] = row["protein_sequence"] or ""
    return seqs


def diff_count(a, b):
    if not a or not b:
        return None
    if a == b:
        return 0
    matched = sum(bl.size for bl
                  in SequenceMatcher(None, a, b, autojunk=False).get_matching_blocks())
    return max(len(a), len(b)) - matched


def strip_mark(value):
    return (value or "").strip().rstrip("*!")


def load_baitset():
    by_chrom = defaultdict(list)
    if not os.path.exists(BAITSET):
        return by_chrom
    for line in open(BAITSET, encoding="utf-8"):
        if line.startswith(("track", "browser", "#")):
            continue
        f = line.split("\t")
        if len(f) < 3:
            continue
        chrom = f[0][3:] if f[0].startswith("chr") else f[0]
        by_chrom[chrom].append((int(f[1]) + 1 - PROBE_PADDING, int(f[2]) + PROBE_PADDING))
    merged = {}
    for chrom, items in by_chrom.items():
        items.sort()
        out = []
        for s, e in items:
            if out and s <= out[-1][1] + 1:
                out[-1] = (out[-1][0], max(out[-1][1], e))
            else:
                out.append((s, e))
        merged[chrom] = out
    return merged


def baits_in(baits, chrom, start, end):
    return [[s, e] for s, e in baits.get(chrom, ()) if e >= start and s <= end]


def genome_nexus_picks(universe_genes):
    """gene -> versioned mskcc canonical transcript, per assembly."""
    picks = {}
    for assembly, name in (("GRCh37",
                            "genome_nexus_canonical_transcripts_per_hgnc_grch37.txt"),
                           ("GRCh38",
                            "genome_nexus_canonical_transcripts_per_hgnc_grch38.txt")):
        found = {}
        for row in read_tsv(os.path.join(HARM, "isoform", name), required=False):
            gene = row.get("current_gene_symbol")
            if gene not in universe_genes:
                continue
            base = (row.get("mskcc_canonical_transcript") or "").strip()
            if not base:
                continue
            version = (row.get("mskcc_canonical_transcript_version") or "").strip()
            found[gene] = f"{base}.{version}" if version else base
        picks[assembly] = found
        print(f"  genome nexus {assembly}: {len(found)} picks in universe")
    return picks


def build_warnings(gene, transcripts, preservation, note, retired):
    """Cautions a reader should see before trusting a comparison for this gene."""
    out = []

    if preservation and preservation.get("clean") == "FALSE":
        shifted = int(preservation.get("shifted") or 0)
        lost = int(preservation.get("lost") or 0)
        mismatch = int(preservation.get("mismatch") or 0)
        bits = []
        if lost:
            bits.append(f"{lost} lost entirely")
        if shifted:
            bits.append(f"{shifted} renumbered")
        if mismatch:
            bits.append(f"{mismatch} landing on a different residue")
        out.append({
            "level": "high" if (lost or not note) else "medium",
            "code": "oncokb_renumbering",
            "text": (f"OncoKB curates this gene on a different transcript than the one "
                     f"chosen here, so {', '.join(bits)}. Any report written against "
                     f"OncoKB's numbering has to be translated before it matches this "
                     f"transcript. "
                     + ("The curator recorded a note for this gene in "
                        "isoform_overrides_at_mskcc_grch38, so the renumbering was "
                        "considered when the transcript was chosen."
                        if note else
                        "The note column for this gene in "
                        "isoform_overrides_at_mskcc_grch38 is empty, so there is no "
                        "record that a curator weighed this renumbering when choosing "
                        "the transcript — worth confirming it was intended.")),
        })
        if preservation.get("frame_note"):
            out.append({
                "level": "medium",
                "code": "oncokb_frame_disagreement",
                "text": (f"OncoKB's own Ensembl and RefSeq transcripts for this gene "
                         f"disagree about where its variants sit. {preservation['frame_note']}."),
            })

    for t in transcripts:
        entries = retired.get((t["base"], t["assembly"]), [])
        for entry in entries:
            if entry["status"] == "wrong_assembly":
                out.append({
                    "level": "medium",
                    "code": "wrong_assembly_transcript",
                    "text": (f"{t['base']} is recorded against {t['assembly']} but only "
                             f"exists in the other assembly's annotation. The transcript "
                             f"itself is fine — it is the assembly label that is wrong."),
                })
            else:
                out.append({
                    "level": "high",
                    "code": "retired_transcript",
                    "text": (f"{t['base']} has been withdrawn and is in neither "
                             f"assembly's current annotation"
                             + (f". Suggested replacement: {entry['successor']} "
                                f"— chosen by rule \"{entry['successor_rule']}\"."
                                if entry["successor"] else
                                ", and no surviving transcript was found for this gene.")
                             + f" Referenced by: {entry['referenced_by']}."),
                })
        if "." not in t["id"].rstrip("*!") and not entries:
            out.append({
                "level": "high",
                "code": "retired_transcript",
                "text": (f"{t['base']} carries no version because it is absent from "
                         f"{t['assembly']}'s current annotation."),
            })
        elif t["id"].endswith("!"):
            out.append({
                "level": "low",
                "code": "guessed_version",
                "text": (f"{t['id'][:-1]} had no version recorded anywhere, so the version "
                         f"from {t['assembly']}'s own RefSeq annotation release was used. "
                         f"A version bump can change the protein, so read any comparison "
                         f"involving it with caution."),
            })
        if t["assembly"] == "GRCh37" and t.get("lift_ok") is False:
            out.append({
                "level": "medium",
                "code": "lift_failed",
                "text": (f"{t['base']} could not be lifted from GRCh37 to GRCh38, so it is "
                         f"not drawn on the shared genomic axis."),
            })
        frac = t.get("baitset_fraction")
        if t["assembly"] == "GRCh38" and frac not in ("", None) and float(frac) < 0.99:
            out.append({
                "level": "medium",
                "code": "baitset_gap",
                "text": (f"Baitset covers only {float(frac) * 100:.1f}% of "
                         f"{t['base']}'s coding bases "
                         f"({t.get('baitset_exons_uncovered') or '?'} exon(s) incomplete)."),
            })

    order = {"high": 0, "medium": 1, "low": 2}
    out.sort(key=lambda w: order[w["level"]])
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genes", help="comma separated subset, for development")
    args = ap.parse_args()

    universe = read_tsv(UNIVERSE)
    universe_genes = {r["current_gene_symbol"] for r in universe}
    wanted = (set(args.genes.split(",")) & universe_genes) if args.genes else universe_genes
    print(f"building {len(wanted)} of {len(universe_genes)} genes")

    panel = {r["current_gene_symbol"]: r for r in read_tsv(PANEL)}
    audit = {r["gene"]: r for r in read_tsv(AUDIT, required=False)}
    preservation = {r["gene"]: r for r in read_tsv(ONCOKB_PRESERVATION, required=False)}
    retired = defaultdict(list)
    for r in read_tsv(RETIRED, required=False):
        retired[(r["retired_id"], r["assembly"])].append(r)
    gn = genome_nexus_picks(universe_genes)

    mskcc = {"GRCh37": {}, "GRCh38": {}}
    notes = {}
    for assembly, name in (("GRCh37", "isoform_overrides_at_mskcc_grch37.txt"),
                           ("GRCh38", "isoform_overrides_at_mskcc_grch38.txt")):
        for row in read_tsv(os.path.join(HARM, "isoform", name)):
            gene = row["current_gene_symbol"]
            mskcc[assembly].setdefault(gene, {})
            if row.get("enst_id"):
                mskcc[assembly][gene]["ensembl"] = row["enst_id"]
            if row.get("refseq_id"):
                mskcc[assembly][gene]["refseq"] = row["refseq_id"]
            if assembly == "GRCh38" and (row.get("note") or "").strip():
                notes[gene] = row["note"].strip()

    mane = defaultdict(dict)
    mane_status = {}
    for row in read_tsv(os.path.join(HARM, "isoform", "MANE.GRCh38.v1.2.summary.txt")):
        gene = row["current_gene_symbol"]
        key = "mane_select" if row["MANE_status"] == "MANE Select" else "mane_plus_clinical"
        mane[gene][key] = {"ensembl": row["Ensembl_nuc"], "refseq": row["RefSeq_nuc"]}
        mane_status[row["Ensembl_nuc"].split(".")[0]] = key
        mane_status[row["RefSeq_nuc"].split(".")[0]] = key

    models = defaultdict(dict)
    for assembly in ("GRCh37", "GRCh38"):
        for row in read_tsv(os.path.join(OUT_DIR,
                                         f"transcript_models_{assembly.lower()}.tsv")):
            models[assembly][row["transcript_base"]] = row
    summaries = defaultdict(dict)
    for assembly in ("GRCh37", "GRCh38"):
        for row in read_tsv(os.path.join(
                OUT_DIR, f"transcript_annotation_summary_{assembly.lower()}.tsv"),
                required=False):
            summaries[assembly][row["transcript_base"]] = row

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

    roles = {}
    for row in read_tsv(ONCOKB_GENES, required=False):
        roles[row["current_gene_symbol"]] = row.get("Gene Type", "")

    oncokb_by_gene = defaultdict(list)
    for row in read_tsv(ONCOKB_VARIANTS, required=False):
        gene = row["current_gene_symbol"]
        if gene not in wanted:
            continue
        m = PROTEIN_RE.match((row.get("Protein Change") or "").strip())
        oncokb_by_gene[gene].append({
            "alteration": row.get("Alteration", ""),
            "protein_change": row.get("Protein Change", ""),
            "position": int(m.group(1)) if m else None,
            "setting": row.get("Setting", ""),
            "oncogenicity": row.get("Oncogenicity", ""),
            "effect": row.get("Mutation Effect", ""),
            "level": row.get("Level", ""),
            "cancer_type": row.get("Cancer Type", ""),
            "drugs": row.get("Drugs(s)", ""),
            "grch37_isoform": row.get("GRCh37 Isoform", ""),
            "grch38_isoform": row.get("GRCh38 Isoform", ""),
        })

    hotspots_by_gene = defaultdict(list)
    for assembly in ("GRCh37", "GRCh38"):
        name = f"hotspots_v2_v3_and_3d_{assembly.lower()}.txt"
        for row in read_tsv(os.path.join(HARM, "annotations", "cancer_hotspots", name),
                            required=False):
            gene = row["current_gene_symbol"]
            if gene not in wanted or assembly != "GRCh38":
                continue
            pos = (row.get("amino_acid_position") or "").strip()
            hotspots_by_gene[gene].append({
                "residue": row.get("residue", ""),
                "position": int(pos) if pos.isdigit() else None,
                "ref_aa": row.get("reference_amino_acid", ""),
                "var_aa": row.get("variant_amino_acid", ""),
                "type": row.get("type", ""),
                "class": row.get("class", ""),
                "total_count": row.get("total_count", ""),
                "transcript_id": row.get("transcript_id", ""),
            })

    germline_by_gene = defaultdict(list)
    for row in read_tsv(GERMLINE, required=False):
        gene = row["current_gene_symbol"]
        if gene not in wanted:
            continue
        germline_by_gene[gene].append({
            "chromosome": row["chromosome"],
            "start": int(row["start_position"]) if row["start_position"] else None,
            "end": int(row["end_position"]) if row["end_position"] else None,
            "ref": row["ref"], "alt": row["alt"],
            "cdna": row["cdna"], "clinvar_id": row["clinvar_id"],
            "classification": row["clinvar_germline_classification"],
            "comments": row["comments"],
            "deep_intronic": row["in_deep_intronic"] == "TRUE",
        })

    gtex = defaultdict(dict)
    for row in read_tsv(GTEX, required=False):
        gtex[row["current_gene_symbol"]][row["transcript_base"]] = {
            "mean": float(row["mean_tpm"] or 0), "median": float(row["median_tpm"] or 0),
            "max": float(row["max_tpm"] or 0), "max_tissue": row["max_tissue"],
            "dataset": row["dataset"],
        }

    clinvar_by_gene = defaultdict(lambda: {"pos": [], "end": [], "ref": [], "alt": [],
                                           "id": [], "cls": []})
    for row in read_tsv(os.path.join(OUT_DIR, "clinvar_in_scope_grch38.tsv"),
                        required=False):
        for gene in row["genes"].split(","):
            if gene not in wanted:
                continue
            bucket = clinvar_by_gene[gene]
            bucket["pos"].append(int(row["start_position"]))
            bucket["end"].append(int(row["end_position"]))
            bucket["ref"].append(row["reference_allele"])
            bucket["alt"].append(row["alternate_allele"])
            bucket["id"].append(row["clinvar_id"])
            bucket["cls"].append(row["significance_class"])

    baits = load_baitset()
    lifter = LiftOver()

    if os.path.isdir(APP) and not args.genes:
        shutil.rmtree(APP)
    os.makedirs(os.path.join(APP, "genes"), exist_ok=True)

    index_genes = []
    lift_failures = 0
    for entry in universe:
        gene = entry["current_gene_symbol"]
        if gene not in wanted:
            continue
        prow = panel.get(gene, {})

        # ---- which transcript each list picks ----
        picks = {k: {"ensembl": "", "refseq": ""} for k, _, _ in LISTS}
        for column, (key, slot) in PANEL_COLUMNS.items():
            value = prow.get(column, "")
            if value and value != "NA":
                picks[key][slot] = value
        for assembly, key in (("GRCh37", "mskcc_isoform_grch37"),
                              ("GRCh38", "mskcc_isoform_grch38")):
            picks[key].update(mskcc[assembly].get(gene, {}))
        for key in ("mane_select", "mane_plus_clinical"):
            if key in mane.get(gene, {}):
                picks[key].update(mane[gene][key])
        for assembly, key in (("GRCh37", "genome_nexus_grch37"),
                              ("GRCh38", "genome_nexus_grch38")):
            value = gn[assembly].get(gene)
            if value:
                picks[key]["ensembl"] = value

        # ---- the distinct transcripts this gene touches ----
        wanted_tx = {}
        for key, _, assembly in LISTS:
            for slot in ("ensembl", "refseq"):
                raw = picks[key][slot]
                if not raw:
                    continue
                base = strip_mark(raw).split(".")[0]
                wanted_tx.setdefault((base, assembly, slot), set()).add(key)

        transcripts, seq_by_id = [], {}
        for (base, assembly, slot), keys in sorted(wanted_tx.items()):
            model = models[assembly].get(base, {})
            summary = summaries[assembly].get(base, {})
            sequence = proteins[(assembly, slot)].get(base, "")
            seq_by_id[base] = sequence
            exon_starts = [int(x) for x in (model.get("exon_starts") or "").split(",") if x]
            exon_ends = [int(x) for x in (model.get("exon_ends") or "").split(",") if x]
            record = {
                "base": base,
                "id": next(iter(sorted(strip_mark(picks[k][slot])
                                       for k in keys if picks[k][slot])), base),
                "assembly": assembly, "type": slot, "lists": sorted(keys),
                "mane": mane_status.get(base),
                "chrom": model.get("chromosome", ""), "strand": model.get("strand", ""),
                "tx_start": int(model["tx_start"]) if model.get("tx_start") else None,
                "tx_end": int(model["tx_end"]) if model.get("tx_end") else None,
                "cds_start": int(model["cds_start"]) if model.get("cds_start") else None,
                "cds_end": int(model["cds_end"]) if model.get("cds_end") else None,
                "exon_starts": exon_starts, "exon_ends": exon_ends,
                "exon_count": len(exon_starts),
                "utr5_length": model.get("utr5_length", ""),
                "utr3_length": model.get("utr3_length", ""),
                "cds_length": model.get("cds_length", ""),
                "codon_count": model.get("codon_count", ""),
                "protein_length": len(sequence) or None,
                "biotype": model.get("biotype", ""),
                "gtex": gtex.get(gene, {}).get(base),
                "baitset_fraction": summary.get("baitset_padded_covered_fraction", ""),
                "baitset_exons_uncovered":
                    summary.get("baitset_padded_exons_not_fully_covered", ""),
                "clinvar_path_lp_coding": summary.get("clinvar_path_lp_coding", ""),
                "modelled": bool(exon_starts),
            }
            # GRCh37 exons lifted onto the GRCh38 axis so one plot can show both.
            if assembly == "GRCh37" and exon_starts:
                lifted_s, lifted_e, ok = [], [], True
                for s, e in zip(exon_starts, exon_ends):
                    got = lifter.convert_interval(record["chrom"], s, e)
                    if got is None:
                        ok = False
                        break
                    lifted_s.append(got[1])
                    lifted_e.append(got[2])
                if ok:
                    record["lifted_exon_starts"] = lifted_s
                    record["lifted_exon_ends"] = lifted_e
                    record["lifted_tx_start"] = min(lifted_s)
                    record["lifted_tx_end"] = max(lifted_e)
                    for field in ("cds_start", "cds_end"):
                        value = record[field]
                        got = lifter.convert(record["chrom"], value) if value else None
                        record[f"lifted_{field}"] = got[1] if got else None
                record["lift_ok"] = ok
                if not ok:
                    lift_failures += 1
            transcripts.append(record)

        # ---- pairwise protein differences ----
        pairs = {}
        bases = [t["base"] for t in transcripts]
        for i, a in enumerate(bases):
            for b in bases[i + 1:]:
                n = diff_count(seq_by_id.get(a), seq_by_id.get(b))
                if n is not None:
                    pairs[f"{a}|{b}"] = n

        counts = {
            "oncokb": len(oncokb_by_gene.get(gene, [])),
            "hotspots": len(hotspots_by_gene.get(gene, [])),
            "clinvar_path_lp": sum(1 for c in clinvar_by_gene.get(gene, {}).get("cls", [])
                                   if c in ("pathogenic", "likely_pathogenic")),
            "germline_intronic": len(germline_by_gene.get(gene, [])),
        }

        warnings = build_warnings(gene, transcripts, preservation.get(gene),
                                  notes.get(gene, ""), retired)

        index_genes.append({
            "gene": gene, "hgnc_id": entry["hgnc_id"],
            "ensembl_gene_id": entry["ensembl_gene_id"],
            "entrez_gene_id": entry["entrez_gene_id"],
            "role": roles.get(gene, ""),
            "note": notes.get(gene, ""),
            "picks": {k: picks[k] for k, _, _ in LISTS},
            "counts": counts,
            "warnings": warnings,
            "pairs": pairs,
        })

        # ---- per-gene shard ----
        chrom = next((t["chrom"] for t in transcripts if t["chrom"]), "")
        starts = [t["tx_start"] for t in transcripts
                  if t["assembly"] == "GRCh38" and t["tx_start"]]
        starts += [t.get("lifted_tx_start") for t in transcripts
                   if t.get("lifted_tx_start")]
        ends = [t["tx_end"] for t in transcripts
                if t["assembly"] == "GRCh38" and t["tx_end"]]
        ends += [t.get("lifted_tx_end") for t in transcripts if t.get("lifted_tx_end")]
        locus = {"chrom": chrom, "start": min(starts) if starts else None,
                 "end": max(ends) if ends else None}

        audit_row = audit.get(gene, {})
        shard = {
            "gene": gene, "hgnc_id": entry["hgnc_id"],
            "ensembl_gene_id": entry["ensembl_gene_id"],
            "role": roles.get(gene, ""), "note": notes.get(gene, ""),
            "warnings": warnings,
            "locus": locus,
            "transcripts": transcripts,
            "pairs": pairs,
            "annotations": {
                "oncokb": oncokb_by_gene.get(gene, []),
                "hotspots": hotspots_by_gene.get(gene, []),
                "clinvar": clinvar_by_gene.get(gene, {"pos": [], "end": [], "ref": [],
                                                      "alt": [], "id": [], "cls": []}),
                "germline_intronic": germline_by_gene.get(gene, []),
            },
            "baitset": (baits_in(baits, chrom, locus["start"], locus["end"])
                        if chrom and locus["start"] else []),
            "audit": {k: audit_row.get(k, "") for k in (
                "picked_enst", "mane_select_enst", "mane_plus_clinical_enst",
                "pick_vs_clinical_diff", "mane_vs_clinical_diff", "annotated_positions",
                "pick_positions_preserved", "pick_positions_shifted",
                "pick_positions_lost", "mane_positions_preserved",
                "mane_positions_shifted", "mane_positions_lost", "rule", "verdict",
            )} if audit_row else None,
        }
        with open(os.path.join(APP, "genes", f"{gene}.json"), "w",
                  encoding="utf-8") as fh:
            json.dump(shard, fh, separators=(",", ":"))

    index = {
        "meta": {
            "ensembl_version": 111, "ensembl_grch37_version": 87,
            "mane_version": "1.2", "gtex_dataset": "gtex_v10 (GENCODE v39)",
            "refseq_grch37": "GRCh37.p13", "refseq_grch38": "GRCh38.p14",
            "gene_count": len(index_genes),
            "lists": [{"key": k, "label": label, "assembly": a} for k, label, a in LISTS],
        },
        "genes": index_genes,
    }
    with open(os.path.join(APP, "index.json"), "w", encoding="utf-8") as fh:
        json.dump(index, fh, separators=(",", ":"))

    size = os.path.getsize(os.path.join(APP, "index.json")) / 1e6
    shard_bytes = sum(os.path.getsize(os.path.join(APP, "genes", f))
                      for f in os.listdir(os.path.join(APP, "genes")))
    print(f"\nwrote {os.path.relpath(APP, ROOT)}/index.json ({size:.1f} MB, "
          f"{len(index_genes)} genes)")
    print(f"      {os.path.relpath(APP, ROOT)}/genes/ "
          f"({shard_bytes / 1e6:.1f} MB total, "
          f"{shard_bytes / max(1, len(index_genes)) / 1000:.0f} KB average)")
    if lift_failures:
        print(f"  {lift_failures} GRCh37 transcripts could not be lifted to GRCh38 "
              f"(flagged with lift_ok=false)")


if __name__ == "__main__":
    main()
