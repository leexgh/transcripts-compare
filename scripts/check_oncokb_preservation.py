#!/usr/bin/env python3
"""Does the MSKCC GRCh38 canonical pick keep every OncoKB variant, at the same codon?

The transcript-id comparison in merge_oncokb.py answers a weaker question -- whether the
ids match. This answers the one that matters: take each OncoKB variant at the protein
position OncoKB curated it on, align OncoKB's transcript to the chosen transcript, and see
whether the variant lands on the same codon, a different codon, or nowhere at all.

  preserved   same codon number and same reference residue -> nothing to do
  shifted     maps to a different codon number -> every report of it must be renumbered
  lost        no counterpart in the chosen transcript -> the variant is uncallable
  mismatch    same codon number but a different reference residue -> the position means
              something different in the two frames, which is worse than a clean shift
  source_bad  the variant does not fit the frame OncoKB curated it in: either the position
              is past its end, or the residue there is not the one the protein change
              names. This is an inconsistency inside OncoKB, not something the chosen
              transcript caused, so it is reported separately and never counted against
              the pick.

OncoKB names both an Ensembl and a RefSeq transcript per gene, and the two do not always
agree. FGFR1 is the clear case: its GRCh38 Isoform column says ENST00000425967 (828 aa),
which hosts only 4 of its 39 protein changes, while its GRCh38 RefSeq column says
NM_001174067 (853 aa), which hosts all 39. So the curation frame is chosen by which
sequence actually validates the protein changes, not by which column it came from, and a
disagreement between the two is reported as a finding in its own right.

Output: files/output/oncokb_preservation_grch38.tsv (one row per gene with any problem)
plus a per-variant listing for the genes that are not clean.

Usage:
  python3 scripts/check_oncokb_preservation.py
"""
from __future__ import annotations

import csv
import os
import re
import sys
from collections import defaultdict
from difflib import SequenceMatcher

csv.field_size_limit(10_000_000)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FILES = os.path.join(ROOT, "files")
OUT_DIR = os.path.join(FILES, "output")
HARM = os.path.join(FILES, "harmonized")

OVERRIDES = os.path.join(HARM, "isoform", "isoform_overrides_at_mskcc_grch38.txt")
ONCOKB_VARIANTS = os.path.join(FILES, "annotations", "oncokb", "output",
                               "oncokb_variants_merged.tsv")
OUT = os.path.join(OUT_DIR, "oncokb_preservation_grch38.tsv")
VARIANT_OUT = os.path.join(OUT_DIR, "oncokb_preservation_variants_grch38.tsv")

# Leading reference residue and position, e.g. "V600E", "R368Qfs*164", "G12".
CHANGE_RE = re.compile(r"^([A-Z])(\d+)")


def read_tsv(path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_proteins(name, id_col):
    seqs = {}
    path = os.path.join(OUT_DIR, name)
    with open(path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            seqs[row[id_col].split(".")[0]] = row["protein_sequence"] or ""
    return seqs


def position_map(a, b):
    mapping = {}
    for block in SequenceMatcher(None, a, b, autojunk=False).get_matching_blocks():
        for k in range(block.size):
            mapping[block.a + k + 1] = block.b + k + 1
    return mapping


def validates(seq, group):
    """How many of the group's protein changes the sequence actually hosts."""
    if not seq:
        return -1
    return sum(1 for v in group
               if v["position"] <= len(seq) and seq[v["position"] - 1] == v["ref_aa"])


def main():
    enst = load_proteins("ensembl_transcripts_grch38.tsv", "ensembl_transcript_id")
    refseq = load_proteins("refseq_transcripts_grch38.tsv", "refseq_transcript_id")

    picks = {}
    for row in read_tsv(OVERRIDES):
        if row["enst_id"]:
            picks[row["current_gene_symbol"]] = row["enst_id"].split(".")[0]

    variants = defaultdict(list)
    for row in read_tsv(ONCOKB_VARIANTS):
        change = (row.get("Protein Change") or "").strip()
        m = CHANGE_RE.match(change)
        if not m:
            continue
        variants[row["current_gene_symbol"]].append({
            "change": change,
            "ref_aa": m.group(1),
            "position": int(m.group(2)),
            "oncokb_enst": (row.get("GRCh38 Isoform") or "").split(".")[0],
            "oncokb_refseq": (row.get("GRCh38 RefSeq") or "").split(".")[0],
            "oncogenicity": row.get("Oncogenicity", ""),
            "level": row.get("Level", ""),
            "setting": row.get("Setting", ""),
        })

    rows, problems, problems_all = [], [], []
    totals = defaultdict(int)
    for gene, items in sorted(variants.items()):
        pick = picks.get(gene)
        if not pick:
            totals["gene not in the GRCh38 overrides"] += 1
            continue
        pick_seq = enst.get(pick, "")
        if not pick_seq:
            totals["chosen transcript has no protein sequence"] += 1
            continue

        by_source = defaultdict(list)
        for v in items:
            by_source[(v["oncokb_enst"], v["oncokb_refseq"])].append(v)

        counts = defaultdict(int)
        detail = []
        frame_notes = []
        for (ens_id, nm_id), group in by_source.items():
            # Use whichever named transcript actually hosts the protein changes.
            ens_seq, nm_seq = enst.get(ens_id, ""), refseq.get(nm_id, "")
            ens_hits, nm_hits = validates(ens_seq, group), validates(nm_seq, group)
            if nm_hits > ens_hits:
                source, source_seq, kind = nm_id, nm_seq, "refseq"
            else:
                source, source_seq, kind = ens_id, ens_seq, "ensembl"
            if ens_seq and nm_seq and abs(ens_hits - nm_hits) > 0:
                frame_notes.append(
                    f"OncoKB names {ens_id} ({len(ens_seq)} aa, hosts {ens_hits}/"
                    f"{len(group)}) and {nm_id} ({len(nm_seq)} aa, hosts {nm_hits}/"
                    f"{len(group)}); using the {kind} frame")
            if not source_seq:
                counts["unknown_source"] += len(group)
                for v in group:
                    detail.append((v, "unknown_source", None, ""))
                continue
            if source == pick or source_seq == pick_seq:
                counts["preserved"] += len(group)
                continue
            mapping = position_map(source_seq, pick_seq)
            for v in group:
                # Does the variant even fit the transcript OncoKB curated it on?
                if v["position"] > len(source_seq):
                    counts["source_bad"] += 1
                    detail.append((v, "source_bad", None,
                                   f"p.{v['position']} is past the end of "
                                   f"{source} ({len(source_seq)} aa)"))
                    continue
                if source_seq[v["position"] - 1] != v["ref_aa"]:
                    counts["source_bad"] += 1
                    detail.append((v, "source_bad", None,
                                   f"{source} has "
                                   f"{source_seq[v['position'] - 1]}{v['position']}, "
                                   f"not {v['ref_aa']}{v['position']}"))
                    continue
                target = mapping.get(v["position"])
                if target is None:
                    counts["lost"] += 1
                    detail.append((v, "lost", None, ""))
                elif target != v["position"]:
                    counts["shifted"] += 1
                    detail.append((v, "shifted", target,
                                   f"{v['ref_aa']}{v['position']} -> "
                                   f"{pick_seq[target - 1]}{target}"))
                elif pick_seq[target - 1] != v["ref_aa"]:
                    counts["mismatch"] += 1
                    detail.append((v, "mismatch", target,
                                   f"{v['ref_aa']}{v['position']} is "
                                   f"{pick_seq[target - 1]}{target} here"))
                else:
                    counts["preserved"] += 1

        bad = counts["shifted"] + counts["lost"] + counts["mismatch"]
        for key in ("preserved", "shifted", "lost", "mismatch", "unknown_source",
                    "source_bad"):
            totals[key] += counts[key]
        if bad:
            problems.append((gene, pick, counts, detail))
        if detail:
            problems_all.append((gene, pick, counts, detail))
        rows.append({
            "gene": gene, "picked_enst": pick,
            "oncokb_enst": ",".join(sorted({e for e, _ in by_source if e})),
            "oncokb_refseq": ",".join(sorted({n for _, n in by_source if n})),
            "frame_note": " | ".join(frame_notes),
            "variants": len(items),
            "preserved": counts["preserved"], "shifted": counts["shifted"],
            "lost": counts["lost"], "mismatch": counts["mismatch"],
            "source_bad": counts["source_bad"],
            "unknown_source": counts["unknown_source"],
            "clean": "TRUE" if bad == 0 else "FALSE",
        })

    with open(OUT, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    # Per-variant listing, so every affected variant is recorded rather than counted.
    variant_rows = []
    for gene, pick, counts, detail in [(g, p, c, d) for g, p, c, d in problems_all]:
        for v, kind, target, text in detail:
            variant_rows.append({
                "gene": gene, "picked_enst": pick, "oncokb_enst": v["oncokb_enst"],
                "protein_change": v["change"], "oncokb_position": v["position"],
                "position_in_pick": target if target else "",
                "outcome": kind, "explanation": text,
                "oncogenicity": v["oncogenicity"], "level": v["level"],
                "setting": v["setting"],
            })
    if variant_rows:
        with open(VARIANT_OUT, "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(variant_rows[0]), delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(variant_rows)
        print(f"wrote {os.path.relpath(VARIANT_OUT, ROOT)} "
              f"({len(variant_rows)} affected variants)")

    clean = sum(1 for r in rows if r["clean"] == "TRUE")
    print(f"genes with OncoKB variants and a GRCh38 pick: {len(rows)}")
    print(f"  clean (every variant preserved): {clean}")
    print(f"  with at least one problem:       {len(problems)}")
    print(f"\nvariant totals: {dict(totals)}")
    print(f"\nwrote {os.path.relpath(OUT, ROOT)}")

    if problems:
        print("\ngenes where OncoKB variants do not survive the chosen transcript:\n")
        problems.sort(key=lambda p: -(p[2]['lost'] * 1000 + p[2]['shifted']))
        for gene, pick, counts, detail in problems:
            bits = [f"{k}={counts[k]}" for k in ("lost", "shifted", "mismatch")
                    if counts[k]]
            print(f"  {gene:<12} pick={pick:<18} {' '.join(bits)}")
            shown = [d for d in detail if d[1] != "unknown_source"][:6]
            for v, kind, target, text in shown:
                label = text or f"{v['change']} has no counterpart"
                flag = v["oncogenicity"] or v["setting"]
                print(f"      {kind:<9} {v['change']:<18} {label:<28} {flag}")
            extra = len([d for d in detail if d[1] != "unknown_source"]) - len(shown)
            if extra > 0:
                print(f"      … and {extra} more")


if __name__ == "__main__":
    main()
