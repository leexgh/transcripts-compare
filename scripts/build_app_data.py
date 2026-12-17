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
from lib_ids import load_protein_index, load_refseq_protein_index  # noqa: E402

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
ONCOKB_VARIANT_DETAIL = os.path.join(OUT_DIR,
                                     "oncokb_preservation_variants_grch38.tsv")
ONCOKB_GENES = os.path.join(FILES, "annotations", "oncokb", "output",
                            "oncokb_genes_merged.tsv")
ONCOKB_VARIANTS = os.path.join(FILES, "annotations", "oncokb", "output",
                               "oncokb_variants_merged.tsv")
GERMLINE = os.path.join(FILES, "annotations", "germline_intronic_variants", "output",
                        "germline_intronic_variants_merged.tsv")
GTEX = os.path.join(FILES, "annotations", "gtex",
                    "gtex_transcript_expression_grch38.tsv")
BAITSET = os.path.join(FILES, "input", "xgen-exome-hyb-panel-v2-probes-hg38.bed")
# The gene page draws probe footprints as recorded, with no capture-reach allowance.
# Overlapping and touching probes are merged so the track shows contiguous blocks rather
# than 415k separate rectangles, but no interval is widened.
PROBE_PADDING = 0

# key, label, assembly, source file kind. Order is the dropdown order.
LISTS = [
    ("mskcc_isoform_grch38", "MSKCC isoform (GRCh38)", "GRCh38"),
    ("lv7_dmp_isoform", "lv7 DMP isoform (clinical)", "GRCh37"),
    ("mane", "MANE", "GRCh38"),
    ("mskcc_isoform_grch37", "MSKCC isoform (GRCh37)", "GRCh37"),
    ("genome_nexus_grch38", "Genome Nexus (GRCh38)", "GRCh38"),
    ("genome_nexus_grch37", "Genome Nexus (GRCh37)", "GRCh37"),
    ("access_heme", "ACCESS Heme", "GRCh37"),
    ("access_heme_v1_variants", "ACCESS Heme v1 variants", "GRCh37"),
    ("access_heme_v2_variants", "ACCESS Heme v2 variants", "GRCh37"),
    ("access_v2", "ACCESS v2", "GRCh37"),
    ("msk_access", "MSK-ACCESS", "GRCh37"),
    ("germline_outside_protein", "Germline outside-protein", "GRCh37"),
    ("forte_h19", "FORTE (GRCh37)", "GRCh37"),
    ("forte_h38", "FORTE (GRCh38)", "GRCh38"),
]
# panel column -> (list key, which slot).
# clinical_refseq is deliberately absent: it is a strict superset of lv7_dmp_isoform that
# agrees with it on 509 of their 513 shared genes, and the 4 disagreements are an artefact
# of combine_genes.R copying an Ensembl override into a RefSeq-named column. It is still
# read below as the reference frame for annotation positions, just not offered as a list.
PANEL_COLUMNS = {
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
# Digits removed so "L265P" and "L252P" share a shape and can be recognised as one variant
# written in two numbering frames.
SHAPE_RE = re.compile(r"\d+")

# Transcripts that identify a particular reading frame of a split gene. CDKN2A is carried
# as two genes throughout, so a list naming only "CDKN2A" has to be resolved to whichever
# frame its transcript belongs to -- and a list carrying both transcripts contributes a
# pick to each gene rather than silently dropping one.
SPLIT_FRAME_BY_TRANSCRIPT = {
    "ENST00000579755": "CDKN2Ap14ARF",
    "NM_058195": "CDKN2Ap14ARF",
    "ENST00000304494": "CDKN2Ap16INK4A",
    "NM_000077": "CDKN2Ap16INK4A",
}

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
    """Version-aware: see lib_ids.ProteinIndex for why the version must not be dropped."""
    return load_protein_index(os.path.join(OUT_DIR, name), id_col)


def diff_count(a, b):
    if not a or not b:
        return None
    if a == b:
        return 0
    matched = sum(bl.size for bl
                  in SequenceMatcher(None, a, b, autojunk=False).get_matching_blocks())
    return max(len(a), len(b)) - matched


def anchor_positions(items, assembly, gene_sequences, proteins):
    """[(position, anchor_sequence)] for annotations that can be placed at all.

    Each annotation is anchored on the transcript it was curated against, not on one
    blanket reference. CIC is the case that forces this: its 9 cancer hotspots are curated
    on ENST00000681038 (2517 aa), so measuring them against the 1608 aa clinical protein
    put R2421 and R2424 past its end and reported them as lost, when in truth they are
    native to the transcript they were curated on.

    When the declared transcript does not carry the named residue, any sequence of the gene
    that does is used instead -- the same fallback the OncoKB preservation check applies.
    """
    anchored = []
    for item in items:
        position, residue = item.get("position"), (item.get("ref_aa") or "")
        if not position:
            continue
        declared_map = item.get("declared") or {}
        if assembly == "ANY":
            declared_ids = [v for v in declared_map.values() if v]
            builds = ("GRCh38", "GRCh37")
        else:
            declared_ids = [declared_map.get(assembly, "")]
            builds = (assembly,)
        candidates = []
        for declared in declared_ids:
            if not declared:
                continue
            kind = "ensembl" if declared.startswith("ENST") else "refseq"
            for build in builds:
                seq = proteins[(build, kind)].get(declared, "")
                if seq:
                    candidates.append(seq)
                    break
        candidates.extend(gene_sequences)
        # 'X' marks a truncating or splice hotspot rather than a named residue, so there
        # is nothing to validate against; any sequence long enough can host it.
        wildcard = not residue or residue[0] in ("X", "*")
        # A stop-codon hotspot sits one past the last residue: PPP4R2's *418 on a 417 aa
        # protein. Protein sequences exclude the stop, so requiring position <= length
        # left it with no host at all and it was counted as lost on the very transcript it
        # was curated for. It is hosted by a protein of exactly position-1 residues.
        stop_codon = residue.startswith("*") or item.get("is_stop", False)
        hosts = next((seq for seq in candidates
                      if (position == len(seq) + 1 if stop_codon
                          else position <= len(seq))
                      and (wildcard or position > len(seq)
                           or seq[position - 1] == residue[0])), "")
        anchored.append((position, hosts))   # "" when nothing can host it
    return anchored


def mapped_position(anchor, candidate, position, cache):
    """Where `position` on the anchor lands on the candidate; None if nowhere."""
    if not anchor or not candidate or not position:
        return None
    if anchor == candidate:
        return position
    # A stop codon sits at length+1 in both, so it maps to the candidate's own stop.
    if position == len(anchor) + 1:
        return len(candidate) + 1
    key = (id(anchor), id(candidate))
    mapping = cache.get(key)
    if mapping is None:
        blocks = SequenceMatcher(None, anchor, candidate,
                                 autojunk=False).get_matching_blocks()
        block_matches = sum(bl.size for bl in blocks)
        # Two sequences of the same length that differ only by substitutions align
        # residue-for-residue, and a position sitting ON a substitution has no matching
        # block -- so the block alignment reports it as having no counterpart at all.
        # HLA-A is the case: NM_001242758.1 and ENST00000376809 are different ALLELES of
        # one 365 aa protein, 15 substitutions apart, and hotspot L180 lands on one of
        # them. Codon 180 plainly exists there, it just carries R instead of L.
        #
        # Identity is used only when it explains at least as many residues as the block
        # alignment does, so a pair whose equal length comes from compensating indels
        # still goes through SequenceMatcher.
        if len(anchor) == len(candidate):
            identity_matches = sum(1 for x, y in zip(anchor, candidate) if x == y)
            if identity_matches >= block_matches:
                mapping = {i + 1: i + 1 for i in range(len(anchor))}
                cache[key] = mapping
                return mapping.get(position)
        mapping = {}
        for bl in blocks:
            for k in range(bl.size):
                mapping[bl.a + k + 1] = bl.b + k + 1
        cache[key] = mapping
    return mapping.get(position)


def reference_sequence(record, label, proteins):
    """The GRCh37 curated transcript's protein, which fixes the baseline numbering."""
    if label == "oncokb":
        declared = (record.get("grch37_isoform") or "").strip()
    else:
        declared = (record.get("declared") or {}).get("GRCh37", "")
    if not declared:
        return ""
    kind = "ensembl" if declared.startswith("ENST") else "refseq"
    return proteins[("GRCh37", kind)].get(declared, "")


def in_reference_frame(record, label, proteins):
    """True when the GRCh37 curated transcript carries this change at the number given."""
    sequence = reference_sequence(record, label, proteins)
    position = record.get("position")
    if not sequence or not position:
        return False
    residue = ((record.get("protein_change") or record.get("ref_aa") or "")[:1])
    if position > len(sequence):
        return False
    return not residue or residue in ("X", "*") or sequence[position - 1] == residue


def outcome_vs_reference(records, transcript_id):
    """{preserved, shifted, lost, allele} for one transcript against the GRCh37 baseline.

    Four exclusive buckets. "shifted" is an annotation that needs a NEW number on this
    transcript because its codon is not the one GRCh37 lists it at; "lost" has no codon
    at all; "allele" keeps the number but the codon carries a different residue, because
    the two records are different reference alleles of one protein (HLA-A's L180 is R180
    on NM_001242758.1). An allele difference is still something that changes when you
    switch transcript, so it is reported rather than folded into "preserved".
    """
    preserved = shifted = lost = allele = total = 0
    for record in records:
        reference = record.get("reference_position")
        if reference is None:
            continue
        total += 1
        placed = (record.get("placed") or {}).get(transcript_id)
        if placed is None:
            lost += 1
        elif placed != reference:
            shifted += 1
        elif (record.get("allele_diff") or {}).get(transcript_id):
            allele += 1
        else:
            preserved += 1
    return {"preserved": preserved, "shifted": shifted, "lost": lost,
            "allele": allele, "total": total}


def record_key(versioned_id, assembly, slot):
    """Exact id + assembly + id type. Never the bare accession: see lib_ids.ProteinIndex."""
    return f"{versioned_id}|{assembly}|{slot}"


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
    """gene -> versioned mskcc canonical transcript, per assembly.

    Genome Nexus keeps one row per HGNC symbol, so a split gene appears once. Its
    mskcc_canonical_transcript_additional column holds the other frame's transcript --
    CDKN2A's row carries ENST00000579755 (p14ARF) as the canonical and ENST00000304494
    (p16INK4A) as additional. Both are emitted, each against its own gene, so p16INK4A is
    not left without a Genome Nexus transcript.
    """
    picks = {}
    for assembly, name in (("GRCh37",
                            "genome_nexus_canonical_transcripts_per_hgnc_grch37.txt"),
                           ("GRCh38",
                            "genome_nexus_canonical_transcripts_per_hgnc_grch38.txt")):
        found, extra = {}, 0
        for row in read_tsv(os.path.join(HARM, "isoform", name), required=False):
            gene = row.get("current_gene_symbol")
            if gene not in universe_genes:
                continue
            for base_col, version_col in (
                    ("mskcc_canonical_transcript",
                     "mskcc_canonical_transcript_version"),
                    ("mskcc_canonical_transcript_additional",
                     "mskcc_canonical_transcript_additional_version")):
                base = (row.get(base_col) or "").strip()
                if not base:
                    continue
                version = (row.get(version_col) or "").strip()
                versioned = f"{base}.{version}" if version else base
                # An additional transcript belongs to whichever frame it encodes.
                target = SPLIT_FRAME_BY_TRANSCRIPT.get(base, gene)
                if target not in universe_genes:
                    continue
                if target not in found:
                    found[target] = versioned
                    if target != gene:
                        extra += 1
        picks[assembly] = found
        print(f"  genome nexus {assembly}: {len(found)} picks in universe"
              + (f" ({extra} from an additional-transcript column)" if extra else ""))
    return picks


def prefer_plus_clinical(gene, select, plus, prefs):
    """Whether MANE Plus Clinical beats MANE Select for this gene, and why.

    Taken only on evidence, not preference: Plus Clinical wins when it keeps an OncoKB
    variant or cancer hotspot that Select loses or moves, or when it alone matches the
    clinical GRCh37 protein. That is the pattern behind every gene where the curators
    chose it -- CDKN2A p14ARF, MITF, SMARCA4 and TCF3.
    """
    entry = prefs.get(gene)
    if not entry:
        return False, ""
    s_base = select["ensembl"].split(".")[0]
    p_base = plus["ensembl"].split(".")[0]
    s_lost, s_moved, s_same = entry.get(s_base, (0, 0, False))
    p_lost, p_moved, p_same = entry.get(p_base, (0, 0, False))
    if p_lost < s_lost:
        return True, (f"MANE Select loses {s_lost - p_lost} annotated position(s) that "
                      f"MANE Plus Clinical keeps")
    if p_lost == s_lost and p_moved < s_moved:
        return True, (f"MANE Select shifts {s_moved - p_moved} more annotated position(s) "
                      f"than MANE Plus Clinical")
    if p_same and not s_same:
        return True, "only MANE Plus Clinical matches the clinical GRCh37 protein"
    return False, ""


def _version_of(row):
    """Version number off the end of a transcript id, for picking the newest."""
    _, _, version = (row.get("transcript_id") or "").partition(".")
    return int(version) if version.isdigit() else 0


def build_warnings(gene, transcripts, preservation, note, retired,
                   collapsed_duplicates=0):
    """Cautions a reader should see before trusting a comparison for this gene."""
    out = []

    # NOTE: no "OncoKB positions shift" warning is emitted here. That comparison is
    # OncoKB's declared transcript against the MSKCC GRCh38 canonical, which is fixed and
    # has nothing to do with the two lists a user selected — it fired even when both
    # lists chose the same transcript (AR, CIC). Whether a switch moves anything is
    # derived in the UI from each transcript's own position profile.
    if preservation and int(preservation.get("unlocatable") or 0):
        out.append({
            "level": "medium",
            "code": "oncokb_unlocatable",
            "text": (f"{preservation['unlocatable']} OncoKB variant(s) for this gene sit "
                     f"at a position that no transcript of the gene carries, so they "
                     f"cannot be placed on any of them. This is a property of OncoKB's "
                     f"annotation, not of the transcripts compared here."),
        })
    # Dual numbering is no longer worth a note: every position is now measured against
    # the GRCh37 curated location, and the duplicate written in the other transcript's
    # numbering is merged into it, so the two names describe one baseline.
    if preservation and preservation.get("frame_note") and not collapsed_duplicates:
        out.append({
            "level": "low",
            "code": "oncokb_frame_disagreement",
            "text": preservation["frame_note"]
                    + ". This describes OncoKB's own annotation, not the comparison "
                      "here.",
        })

    for t in transcripts:
        entries = retired.get((t["base"], t["assembly"]), [])
        for entry in entries:
            if entry["status"] == "wrong_assembly":
                out.append({
                    "transcript": t["id"],
                    "level": "medium",
                    "code": "wrong_assembly_transcript",
                    "text": (f"{t['base']} is recorded against {t['assembly']} but only "
                             f"exists in the other assembly's annotation. The transcript "
                             f"itself is fine — it is the assembly label that is wrong."),
                })
            else:
                out.append({
                    "transcript": t["id"],
                    "level": "high",
                    "code": "retired_transcript",
                    "text": (f"{t['base']} no longer exists in either assembly's "
                             f"annotation — it has been withdrawn by RefSeq/Ensembl"
                             + (f". The closest current transcript for this gene is "
                                f"{entry['successor']}"
                                + (", which encodes the same protein, so nothing moves."
                                   if entry["successor_rule"].startswith("1 ")
                                   else ", but it encodes a different protein, so "
                                        "positions recorded against the old id may not "
                                        "carry over.")
                                if entry["successor"] else
                                ", and this gene has no surviving transcript at all.")
                             + f" Still referenced by: {entry['referenced_by']}."),
                })
        if "." not in t["id"].rstrip("*!") and not entries:
            out.append({
                "transcript": t["id"],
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
                "transcript": t["id"],
                "level": "medium",
                "code": "lift_failed",
                "text": (f"{t['base']} could not be lifted from GRCh37 to GRCh38, so it is "
                         f"not drawn on the shared genomic axis."),
            })
        # A coding model should spell exactly the protein shown: cds_length covers the
        # stop codon, so it is 3 * (aa + 1). Two different things break that, and they
        # need different wording -- one is a substituted version, the other is the
        # transcript's own release disagreeing with its own protein record.
        cds = int(t["cds_length"]) if t.get("cds_length") else 0
        aa = t.get("protein_length") or 0
        model_disagrees = bool(cds and aa and cds % 3 == 0 and cds != 3 * (aa + 1))
        if t.get("model_from_version") and aa and cds:
            if cds != 3 * (aa + 1):
                out.append({
                    "transcript": t["id"],
                    "level": "medium",
                    "code": "model_version_substituted",
                    "text": (f"No {t['assembly']} annotation release available here "
                             f"carries {t['id']}, so the structure drawn is "
                             f"{t['model_from_version']}'s. That version encodes a "
                             f"different protein ({t['protein_length']} aa here vs "
                             f"{int(t['cds_length']) // 3 - 1} aa in the model), so the "
                             f"exon boundaries and UTR lengths shown are not this "
                             f"transcript's."),
                })
        elif model_disagrees:
            # Same hazard, different cause: nothing was substituted, the release that
            # annotates this exact version spells a different number of residues than its
            # own protein record. Positions mapped through the exons will not line up
            # with positions counted along the sequence.
            implied = cds // 3 - 1
            out.append({
                "transcript": t["id"],
                "level": "low" if abs(implied - aa) <= 1 else "medium",
                "code": "model_protein_disagreement",
                "text": (f"{t['assembly']}'s annotation of {t['id']} codes for "
                         f"{implied} aa, but its protein record is {aa} aa. The exon "
                         f"structure and the sequence disagree about this transcript, so "
                         f"genomic and protein positions may not correspond."),
            })

        # Baitset gaps are deliberately NOT warned on. Partial probe coverage of an
        # exon is treated as covered, because capture pulls in fragments past each probe.
        # See docs/TO_VERIFY.md -- this needs checking against real coverage data.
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
    shifts = defaultdict(list)
    for r in read_tsv(ONCOKB_VARIANT_DETAIL, required=False):
        shifts[r["gene"]].append({
            "change": r["protein_change"],
            "from": r["oncokb_position"], "to": r["position_in_pick"],
            "outcome": r["outcome"], "oncogenicity": r["oncogenicity"],
            "level": r["level"], "explanation": r["explanation"],
        })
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
    # Accession-level, used only to say "same accession, different version" -- never to
    # claim a transcript is MANE.
    mane_accessions = {}
    mane_prefs = {}
    for row in read_tsv(os.path.join(HARM, "isoform", "MANE.GRCh38.v1.2.summary.txt")):
        gene = row["current_gene_symbol"]
        key = "mane_select" if row["MANE_status"] == "MANE Select" else "mane_plus_clinical"
        mane[gene][key] = {"ensembl": row["Ensembl_nuc"], "refseq": row["RefSeq_nuc"]}
        # MANE is defined on GRCh38 at one specific version. Matching on the bare
        # accession tagged 1,244 transcripts as MANE that are not -- almost all of them
        # GRCh37 transcripts sharing an accession with a GRCh38 MANE transcript, which can
        # encode a different protein. Exact versioned ids only.
        mane_status[row["Ensembl_nuc"]] = key
        mane_status[row["RefSeq_nuc"]] = key
        mane_accessions[row["Ensembl_nuc"].split(".")[0]] = key
        mane_accessions[row["RefSeq_nuc"].split(".")[0]] = key

    # Keyed by the exact versioned id, with every version of an accession kept so a
    # fallback can be reported rather than made silently. Keying by accession alone drew
    # MYD88's NM_002468.4 (309 aa) using NM_002468.5's exon model (296 aa), so the track
    # and the UTR/CDS figures described a different transcript than the protein did.
    models = defaultdict(dict)
    models_by_base = defaultdict(lambda: defaultdict(list))
    for assembly in ("GRCh37", "GRCh38"):
        for row in read_tsv(os.path.join(OUT_DIR,
                                         f"transcript_models_{assembly.lower()}.tsv")):
            models[assembly][row["transcript_id"]] = row
            models_by_base[assembly][row["transcript_base"]].append(row)
    # Keyed by the exact version for the same reason the models are: ClinVar and baitset
    # counts are computed per exon model, and two versions of one accession can differ in
    # their exons. Keying on the accession alone let whichever version sorted last decide
    # the counts shown for every version.
    summaries = defaultdict(dict)
    summaries_by_base = defaultdict(dict)
    for assembly in ("GRCh37", "GRCh38"):
        for row in read_tsv(os.path.join(
                OUT_DIR, f"transcript_annotation_summary_{assembly.lower()}.tsv"),
                required=False):
            summaries[assembly][row["transcript_id"]] = row
            base = row["transcript_base"]
            kept = summaries_by_base[assembly].get(base)
            if kept is None or _version_of(row) > _version_of(kept):
                summaries_by_base[assembly][base] = row

    proteins = {
        ("GRCh37", "ensembl"): load_proteins("ensembl_transcripts_grch37.tsv",
                                             "ensembl_transcript_id"),
        ("GRCh38", "ensembl"): load_proteins("ensembl_transcripts_grch38.tsv",
                                             "ensembl_transcript_id"),
        # RefSeq indexes are backfilled from the other assembly: an accession.version
        # encodes the same protein either way, and 23 of 27 "missing" versions live there.
        ("GRCh37", "refseq"): load_refseq_protein_index(OUT_DIR, "GRCh37"),
        ("GRCh38", "refseq"): load_refseq_protein_index(OUT_DIR, "GRCh38"),
    }

    # Evidence for the MANE Select vs Plus Clinical decision: for each gene carrying both,
    # how each one treats the positions OncoKB and cancer hotspots curated on the clinical
    # GRCh37 protein.
    annotated = defaultdict(set)
    for row in read_tsv(ONCOKB_VARIANTS, required=False):
        m = PROTEIN_RE.match((row.get("Protein Change") or "").strip())
        if m:
            annotated[row["current_gene_symbol"]].add(int(m.group(1)))
    for row in read_tsv(os.path.join(HARM, "annotations", "cancer_hotspots",
                                     "hotspots_v2_v3_and_3d_grch38.txt"), required=False):
        pos = (row.get("amino_acid_position") or "").strip()
        if pos.isdigit():
            annotated[row["current_gene_symbol"]].add(int(pos))
    for gene, entry in mane.items():
        if "mane_select" not in entry or "mane_plus_clinical" not in entry:
            continue
        clinical_id = (panel.get(gene, {}).get("clinical_refseq") or "").rstrip("*!")
        clinical = proteins[("GRCh37", "refseq")].get(clinical_id, "")
        positions = annotated.get(gene, set())
        stats = {}
        for key in ("mane_select", "mane_plus_clinical"):
            base = entry[key]["ensembl"].split(".")[0]
            seq = proteins[("GRCh38", "ensembl")].get(entry[key]["ensembl"], "")
            lost = moved = 0
            if clinical and seq and positions and clinical != seq:
                mapping = {}
                for bl in SequenceMatcher(None, clinical, seq,
                                          autojunk=False).get_matching_blocks():
                    for k in range(bl.size):
                        mapping[bl.a + k + 1] = bl.b + k + 1
                lost = sum(1 for p in positions if p not in mapping)
                moved = sum(1 for p in positions
                            if mapping.get(p) not in (None, p))
            stats[base] = (lost, moved, bool(clinical) and seq == clinical)
        mane_prefs[gene] = stats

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

    # Kept per assembly rather than merged. The two files describe the same hotspots but
    # in different frames -- CIC's X151 on GRCh37 is X1060 on GRCh38 -- so there is no
    # stable key to merge on, and merging on (residue, position) simply double counted.
    # A GRCh37 transcript is judged against the GRCh37 curation and a GRCh38 one against
    # GRCh38, which is the point: a shift across builds is an artefact, not a finding.
    hotspots_by_assembly = {"GRCh37": defaultdict(list), "GRCh38": defaultdict(list)}
    for assembly in ("GRCh37", "GRCh38"):
        name = f"hotspots_v2_v3_and_3d_{assembly.lower()}.txt"
        for row in read_tsv(os.path.join(HARM, "annotations", "cancer_hotspots", name),
                            required=False):
            gene = row["current_gene_symbol"]
            if gene not in wanted:
                continue
            pos = (row.get("amino_acid_position") or "").strip()
            declared = (row.get("transcript_id") or "").strip()
            version = (row.get("transcript_id_version") or "").strip()
            hotspots_by_assembly[assembly][gene].append({
                "assembly": assembly,
                "declared": {assembly: (f"{declared}.{version}" if declared and version
                                        else declared)},
                "residue": row.get("residue", ""),
                "position": int(pos) if pos.isdigit() else None,
                "ref_aa": row.get("reference_amino_acid", ""),
                "var_aa": row.get("variant_amino_acid", ""),
                "type": row.get("type", ""),
                "class": row.get("class", ""),
                "total_count": row.get("total_count", ""),
                "transcript_id": declared,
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
    duplicate_oncokb = {}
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
        # MANE is one list. Select is the default; Plus Clinical is taken only when it
        # demonstrably keeps something Select would lose or move, which is the situation
        # MANE Plus Clinical exists for.
        mane_entry = mane.get(gene, {})
        mane_choice, mane_reason = "", ""
        if mane_entry:
            select = mane_entry.get("mane_select")
            plus = mane_entry.get("mane_plus_clinical")
            chosen, mane_choice = select, "select"
            if plus and select:
                better, reason = prefer_plus_clinical(gene, select, plus, mane_prefs)
                if better:
                    chosen, mane_choice, mane_reason = plus, "plus_clinical", reason
            elif plus and not select:
                chosen, mane_choice = plus, "plus_clinical"
                mane_reason = "no MANE Select exists for this gene"
            if chosen:
                picks["mane"].update(chosen)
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
                # Keyed by the EXACT versioned id: NM_002468.4 (309 aa) and NM_002468.5
                # (296 aa) are different proteins and must never share a record. The id
                # type decides which table is consulted, so an Ensembl id recorded in a
                # RefSeq-named column still resolves against Ensembl.
                exact = strip_mark(raw)
                tx_entry = wanted_tx.setdefault((exact, assembly), {"lists": set()})
                tx_entry["lists"].add(key)

        transcripts, seq_by_id, version_misses = [], {}, []
        for (referenced, assembly), tx_entry in sorted(wanted_tx.items()):
            keys = tx_entry["lists"]
            base = referenced.split(".")[0]
            slot = "ensembl" if base.startswith("ENST") else "refseq"
            model = models[assembly].get(referenced)
            model_from = ""
            if model is None:
                # No model for this exact version. Use another version of the accession,
                # but say so -- it is only safe when the protein is unchanged.
                others = models_by_base[assembly].get(base, [])
                model = max(others, key=lambda r: int(r["transcript_version"] or 0)) \
                    if others else {}
                model_from = model.get("transcript_id", "")
            summary = (summaries[assembly].get(referenced)
                       or summaries_by_base[assembly].get(base, {}))
            # Look the sequence up by the exact id a list named, not by the accession:
            # NM_002468.4 and NM_002468.5 are different proteins.
            index = proteins[(assembly, slot)]
            sequence = index.get(referenced, "")
            # Only a list that named a SPECIFIC version can mismatch. A bare accession
            # was completed by the version resolver and already carries its own mark.
            if ("." in referenced and not index.has_exact(referenced)
                    and index.versions_of(base)):
                available = sorted(index.versions_of(base))
                version_misses.append((referenced, assembly, available[-1], available))
            seq_by_id[record_key(referenced, assembly, slot)] = sequence
            exon_starts = [int(x) for x in (model.get("exon_starts") or "").split(",") if x]
            exon_ends = [int(x) for x in (model.get("exon_ends") or "").split(",") if x]
            record = {
                "base": base,
                "id": referenced,
                "assembly": assembly, "type": slot, "lists": sorted(keys),
                "mane": mane_status.get(referenced),
                "mane_other_version": (mane_accessions.get(base)
                                       if not mane_status.get(referenced) else None),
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
                "baitset_exons_untargeted": summary.get("baitset_exons_untargeted", ""),
                "baitset_large_exons_partial":
                    summary.get("baitset_large_exons_partial", ""),
                "clinvar_path_lp_coding": summary.get("clinvar_path_lp_coding", ""),
                "modelled": bool(exon_starts),
                # set when the drawn structure comes from a different version
                "model_from_version": model_from or None,
                "model_release": model.get("release", "") or None,
                "protein": sequence,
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

        # ---- GTEx ranking within the gene ----
        # Ranked against EVERY transcript GTEx reports for the gene, not just the ones an
        # isoform list happens to name. Ranking within the shard made PBRM1's
        # ENST00000394830 "highest" at 0.0108 TPM, when GTEx has 20 PBRM1 transcripts and
        # the top one is 6.72 TPM.
        all_expressed = sorted(gtex.get(gene, {}).items(), key=lambda kv: -kv[1]["mean"])
        rank_of = {base: i + 1 for i, (base, _) in enumerate(all_expressed)}
        for t in transcripts:
            if t.get("gtex"):
                t["gtex"]["rank"] = rank_of.get(t["base"])
                t["gtex"]["gene_transcripts_in_gtex"] = len(all_expressed)
                t["gtex"]["gene_top_mean"] = (all_expressed[0][1]["mean"]
                                              if all_expressed else None)
            elif all_expressed:
                # GTEx quantifies against GENCODE v39, so an accession minted after that
                # release has no entry however well expressed the gene is -- PBRM1's
                # ENST00000707071 is a clear case. Saying only "not in GTEx" reads like a
                # gap in the gene's data, so the gene's context is attached instead.
                own = t.get("protein") or ""
                nearest = None
                if own:
                    scored = []
                    for other_base, gtex_row in all_expressed:
                        other = proteins[("GRCh38", "ensembl")].get(other_base, "")
                        if other:
                            scored.append((abs(len(other) - len(own)), other_base,
                                           gtex_row["mean"], len(other)))
                    if scored:
                        scored.sort()
                        delta, other_base, mean, length = scored[0]
                        nearest = {"base": other_base, "aa": length, "aa_delta": delta,
                                   "mean": mean, "rank": rank_of.get(other_base)}
                t["gtex_absent"] = {
                    "gene_transcripts_in_gtex": len(all_expressed),
                    "gene_top_mean": all_expressed[0][1]["mean"],
                    "nearest": nearest,
                    "reason": ("this accession is not in GENCODE v39, the annotation GTEx "
                               "v10 quantifies against"),
                }

        # ---- how each transcript treats the annotated positions ----
        # Measured against the clinical GRCh37 protein where there is one, because that is
        # the frame OncoKB and cancer hotspots were curated in. Reported per transcript so
        # any two lists can be compared without recomputing.
        gene_sequences = [seq for seq in (
            seq_by_id.get(record_key(strip_mark(t["id"]), t["assembly"], t["type"]), "")
            for t in transcripts) if seq]
        onco_items = [{"position": v["position"],
                       "ref_aa": (v["protein_change"] or "")[:1],
                       "declared": {"GRCh38": v["grch38_isoform"],
                                    "GRCh37": v["grch37_isoform"]}}
                      for v in oncokb_by_gene.get(gene, [])]
        # One canonical hotspot set per gene, and it is the GRCh37 one. The two files
        # describe the same hotspots in different frames -- 679 of 682 genes have
        # identical counts -- so taking both would double count. GRCh37 is the reference
        # frame throughout: the question this answers is "against the GRCh37 curated
        # location, does this transcript need a new number?", so GRCh38 is used only for
        # genes the GRCh37 file does not cover at all.
        canonical_hotspots = hotspots_by_assembly["GRCh37"].get(gene) or []
        hotspot_frame = "GRCh37"
        if not canonical_hotspots:
            canonical_hotspots = hotspots_by_assembly["GRCh38"].get(gene) or []
            hotspot_frame = "GRCh38"
        hot_items = [{"position": h["position"], "ref_aa": h["ref_aa"],
                      "declared": h["declared"],
                      "is_stop": (h["residue"] or "").startswith("*")}
                     for h in canonical_hotspots]
        # Anchored on the GRCh37 curation. A protein alignment is build independent, so a
        # position anchored on a GRCh37 transcript places correctly on a GRCh38 one; what
        # the frame fixes is the BASELINE every transcript is measured against, so
        # "shifted" always means "needs a different number from the one GRCh37 lists".
        anchored = {
            "oncokb": anchor_positions(onco_items, "GRCh37", gene_sequences, proteins),
            "hotspots": anchor_positions(hot_items, hotspot_frame, gene_sequences,
                                         proteins),
        }

        map_cache = {}
        allele_differences = []

        # Where each annotation lands on EVERY transcript of the gene, both builds, so
        # the gene page can show a position table for whichever pair is selected without
        # re-aligning in the browser, and so each transcript can be counted against the
        # GRCh37 baseline below.
        #
        # OncoKB lists the same variant more than once: in two numbering frames (MYD88's
        # L265P and L252P are one variant on a 309 aa and a 296 aa transcript), and again
        # when a change is curated both somatically and in the germline. Left alone this
        # double counts every position. Records that describe the same change AND land on
        # the same codon of every transcript are merged further down.
        for label, items, records in (("oncokb", onco_items, oncokb_by_gene.get(gene, [])),
                                      ("hotspots", hot_items, canonical_hotspots)):
            pool = anchored[label]
            for i, record in enumerate(records):
                anchor = pool[i][1] if i < len(pool) else ""
                placed = {
                    t["id"]: mapped_position(
                        anchor,
                        seq_by_id.get(record_key(strip_mark(t["id"]), t["assembly"],
                                                 t["type"]), ""),
                        items[i]["position"], map_cache)
                    for t in transcripts
                }
                record["placed"] = placed
                # The baseline every transcript is measured against: where this
                # annotation sits in the GRCh37 curation's own numbering. Computed by
                # mapping the anchor onto the GRCh37 declared transcript rather than
                # trusting the number as written, so OncoKB's two numberings of one
                # variant agree on their baseline instead of each claiming its own.
                ref_seq = reference_sequence(record, label, proteins)
                position = items[i]["position"]
                record["reference_position"] = (
                    mapped_position(anchor, ref_seq, position, map_cache)
                    if ref_seq and ref_seq != anchor else position)
                # The codon exists but carries a different residue. Worth saying out
                # loud rather than leaving the reader to wonder why a hotspot named for
                # one amino acid sits on another: it means the two records are different
                # reference alleles, not different isoforms.
                # Narrow on purpose: only where the ANCHOR really does carry the named
                # residue at that codon and the candidate is the same length, so the two
                # are the same protein read from different reference alleles. Comparing
                # residues in general would re-report every case where OncoKB's own
                # numbering does not match its declared transcript, which has its own
                # warning, and would fire on all of a gene's transcripts at once.
                expected_aa = (items[i].get("ref_aa") or "")[:1]
                anchored_ok = bool(expected_aa and expected_aa not in ("X", "*")
                                   and anchor and position
                                   and position <= len(anchor)
                                   and anchor[position - 1] == expected_aa)
                if anchored_ok:
                    for t in transcripts:
                        at = placed.get(t["id"])
                        seq = seq_by_id.get(record_key(strip_mark(t["id"]), t["assembly"],
                                                       t["type"]), "")
                        if (at and seq and len(seq) == len(anchor)
                                and at <= len(seq) and seq[at - 1] != expected_aa):
                            allele_differences.append(
                                (t["id"], label,
                                 record.get("protein_change") or record.get("residue")
                                 or f"{expected_aa}{position}",
                                 expected_aa, seq[at - 1], at))
                            record.setdefault("allele_diff", {})[t["id"]] = (
                                f"{expected_aa}{at}\u2192{seq[at - 1]}{at}")

        # ---- pairwise protein differences ----
        # Pairs are keyed by the FULL versioned id on both sides. Keying by accession
        # collided: MYD88 carries NM_002468.4 (309 aa, GRCh37) and NM_002468.5 (296 aa,
        # GRCh38), so one pair overwrote the other and the 13-residue difference between
        # the clinical and GRCh38 transcripts was reported as zero.
        pairs = {}
        entries = [(strip_mark(t["id"]),
                    record_key(strip_mark(t["id"]), t["assembly"], t["type"]))
                   for t in transcripts]
        for i, (id_a, key_a) in enumerate(entries):
            for id_b, key_b in entries[i + 1:]:
                n = diff_count(seq_by_id.get(key_a), seq_by_id.get(key_b))
                if n is not None:
                    pairs["|".join(sorted((id_a, id_b)))] = n

        # ---- collapse duplicate OncoKB records, then build the position arrays ----
        onco_records = oncokb_by_gene.get(gene, [])
        keep, seen = [], {}
        for i, record in enumerate(onco_records):
            change = record["protein_change"] or record["alteration"]
            if record["position"] is None:
                keep.append(i)                       # nothing to collapse on
                continue
            # same change shape (residue letters, position ignored) landing on the same
            # codon of every transcript == the same variant written twice
            key = (SHAPE_RE.sub("#", change),
                   tuple(sorted((record["placed"] or {}).items())))
            if key in seen:
                first = onco_records[seen[key]]
                # The survivor must be the one written in GRCh37's numbering, so the name
                # shown and the baseline it is measured against agree. MYD88's L265P and
                # L252P are one variant; keeping whichever happened to come first in the
                # file would have labelled it L252P while measuring it at 265.
                if (in_reference_frame(record, "oncokb", proteins)
                        and not in_reference_frame(first, "oncokb", proteins)):
                    record["aliases"] = first.pop("aliases", [])
                    other = first["protein_change"] or first["alteration"]
                    if other != change:
                        record["aliases"].append(other)
                    keep[keep.index(seen[key])] = i
                    seen[key] = i
                    continue
                aliases = first.setdefault("aliases", [])
                if change != (first["protein_change"] or first["alteration"]):
                    aliases.append(change)
                continue
            seen[key] = i
            keep.append(i)
        collapsed = len(onco_records) - len(keep)
        if collapsed:
            duplicate_oncokb[gene] = collapsed
        oncokb_records = [onco_records[i] for i in keep]
        # Counted against the GRCh37 curated location, not against the other transcript:
        # "how many of these variants need a new number if this is the transcript used".
        for t in transcripts:
            t["oncokb_positions"] = outcome_vs_reference(oncokb_records, t["id"])
            t["hotspots_positions"] = outcome_vs_reference(canonical_hotspots, t["id"])
        counts = {
            "oncokb": len(oncokb_records),
            "hotspots": len(canonical_hotspots),
            "clinvar_path_lp": sum(1 for c in clinvar_by_gene.get(gene, {}).get("cls", [])
                                   if c in ("pathogenic", "likely_pathogenic")),
            "germline_intronic": len(germline_by_gene.get(gene, [])),
        }

        warnings = build_warnings(gene, transcripts, preservation.get(gene),
                                  notes.get(gene, ""), retired,
                                  duplicate_oncokb.get(gene, 0))
        for referenced, assembly, used, available in version_misses:
            warnings.append({
                "transcript": referenced,
                "level": "medium",
                "code": "version_not_in_assembly",
                "text": (f"A list names {referenced}, but {assembly}'s annotation only "
                         f"carries version(s) {', '.join(str(v) for v in available)} of "
                         f"that accession. Version {used} was used instead, which may "
                         f"encode a different protein."),
            })
        # Annotations whose codon exists on a transcript but carries a different
        # residue. The pair are different reference ALLELES of one protein, not
        # different isoforms, so the position is kept rather than reported as lost.
        by_transcript = defaultdict(list)
        for tid, kind, name, expected_aa, found_aa, at in allele_differences:
            by_transcript[tid].append((kind, name, expected_aa, found_aa, at))
        for tid, rows in sorted(by_transcript.items()):
            shown = ", ".join(f"{name} ({exp}{at}\u2192{got}{at})"
                              for _, name, exp, got, at in rows[:4])
            more = f" and {len(rows) - 4} more" if len(rows) > 4 else ""
            kinds = "/".join(sorted({"OncoKB variant" if l == "oncokb"
                                     else "cancer hotspot" for l, *_ in rows}))
            warnings.append({
                "transcript": tid,
                "level": "low",
                "code": "reference_allele_difference",
                "text": (f"{len(rows)} {kinds} position(s) exist on {tid} but carry a "
                         f"different residue there: {shown}{more}. The codon is present "
                         f"and keeps its number \u2014 this is a different reference "
                         f"allele of the same protein, not a different isoform."),
            })

        index_genes.append({
            "gene": gene, "hgnc_id": entry["hgnc_id"],
            "ensembl_gene_id": entry["ensembl_gene_id"],
            "entrez_gene_id": entry["entrez_gene_id"],
            "role": roles.get(gene, ""),
            "note": notes.get(gene, ""),
            "picks": {k: picks[k] for k, _, _ in LISTS},
            "counts": counts,
            "warnings": warnings,
            # versioned transcript id -> MANE status, so the table can tag a pick without
            # loading the gene's shard
            "mane": {t["id"]: t["mane"] for t in transcripts if t["mane"]},
            # Per-transcript annotation outcomes, so the table can filter on whether a
            # switch moves OncoKB positions, moves hotspots, or changes ClinVar coverage
            # without fetching every shard.
            "tx": {
                t["id"]: {
                    "ok": [t["oncokb_positions"]["preserved"],
                           t["oncokb_positions"]["shifted"],
                           t["oncokb_positions"]["lost"],
                           t["oncokb_positions"]["allele"]],
                    "hs": [t["hotspots_positions"]["preserved"],
                           t["hotspots_positions"]["shifted"],
                           t["hotspots_positions"]["lost"],
                           t["hotspots_positions"]["allele"]],
                    "cv": int(t["clinvar_path_lp_coding"] or 0),
                }
                for t in transcripts
                if t.get("oncokb_positions") and t.get("hotspots_positions")
            },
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
                "oncokb": oncokb_records,
                # The GRCh37 set wherever one exists -- the frame every position is
                # measured against. Storing the GRCh38 list here instead put the gene
                # page's hotspot table in a different frame from its counts.
                "hotspots": canonical_hotspots,
                "clinvar": clinvar_by_gene.get(gene, {"pos": [], "end": [], "ref": [],
                                                      "alt": [], "id": [], "cls": []}),
                "germline_intronic": germline_by_gene.get(gene, []),
            },
            "oncokb_shifts": shifts.get(gene, []),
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
            "mane_version": "1.2", "gtex_dataset": "gtex_v11 (GENCODE v47)",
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
    if duplicate_oncokb:
        total = sum(duplicate_oncokb.values())
        worst = sorted(duplicate_oncokb.items(), key=lambda kv: -kv[1])[:5]
        print(f"  collapsed {total} duplicate OncoKB records across "
              f"{len(duplicate_oncokb)} genes (same variant written twice); "
              f"largest: {worst}")
    if lift_failures:
        print(f"  {lift_failures} GRCh37 transcripts could not be lifted to GRCh38 "
              f"(flagged with lift_ok=false)")


if __name__ == "__main__":
    main()
