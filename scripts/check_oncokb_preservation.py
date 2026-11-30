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
  frame_off   the variant does not sit where OncoKB's declared Ensembl transcript says it
              does, so an anchor sequence was used to locate it. Recorded alongside the
              preserved/shifted outcome, because it is an OncoKB numbering inconsistency
              rather than anything the chosen transcript caused.
  unlocatable no sequence for the gene hosts the protein change at all, so nothing can be
              said about whether the chosen transcript keeps it.

OncoKB's canonical transcript is the Ensembl one; the RefSeq column is a cross-reference,
not an alternative frame. So the Ensembl transcript is always what gets reported as
OncoKB's transcript, and its id is used with the version OncoKB's own release implies --
Ensembl 87 for a GRCh37 id, Ensembl 111 for a GRCh38 id.

Anchors span BOTH assemblies. OncoKB often numbers a variant on its GRCh37 transcript even
where the GRCh38 one is declared: MYD88's L265P sits at 265 on ENST00000396334 (GRCh37,
309 aa) but the GRCh38 transcript is 296 aa, so searching GRCh38 alone made the single most
famous variant in the gene look unplaceable when it is simply shifted to 252.

It is not always what the protein numbering follows, though. FGFR1 is the clear case: its
declared ENST00000425967 is 828 aa, but that transcript is NM_001174067 (853 aa) with 33
N-terminal residues removed, and the protein changes are numbered on the longer form -- so
p.840 is past the end of the very transcript OncoKB names. When that happens the variant is
located using whichever sequence does host it (an anchor), and the result is still reported
against the chosen transcript. FGFR1's R840Q is not lost: the residue maps to p.809 of the
chosen ENST00000447712, a shift of -31. A variant is only called lost when an anchor exists
and the residue still has no aligned counterpart.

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

# Leading reference residue and position, e.g. "V600E", "R368Qfs*164".
CHANGE_RE = re.compile(r"^([A-Z])(\d+)")

# Alterations that are not a single-residue substitution and so have no reference residue
# to follow across transcripts. Excluded rather than reported as problems: OncoKB writes
# splice sites as X380_splice, fusions as A::B Fusion, and ranges as P272_R358del, and AR's
# splice variants are named V1..V9, all of which the leading-residue pattern misreads.
NOT_A_SUBSTITUTION = [
    re.compile(r"::"),                       # fusions
    re.compile(r"^X\d+_splice", re.I),       # splice sites
    re.compile(r"^[A-Z]\d+_[A-Z]?\d+"),      # ranges: P272_R358del, A504_Y505ins
    re.compile(r"^[A-Z]\d+$"),               # bare names such as AR's V7
    re.compile(r"^[A-Z]\d+[A-Z]{2,}$"),      # AR's V567ES
]


def is_substitution(change):
    return not any(p.search(change) for p in NOT_A_SUBSTITUTION)


def read_tsv(path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_proteins(name, id_col):
    """Version-aware; see lib_ids.ProteinIndex."""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from lib_ids import load_protein_index
    return load_protein_index(os.path.join(OUT_DIR, name), id_col)


def position_map(a, b):
    mapping = {}
    for block in SequenceMatcher(None, a, b, autojunk=False).get_matching_blocks():
        for k in range(block.size):
            mapping[block.a + k + 1] = block.b + k + 1
    return mapping


def hosts(seq, v):
    """Whether the sequence carries the named reference residue at the named position."""
    return bool(seq) and v["position"] <= len(seq) and seq[v["position"] - 1] == v["ref_aa"]


def validates(seq, group):
    """How many of the group's protein changes the sequence actually hosts."""
    if not seq:
        return -1
    return sum(1 for v in group if hosts(seq, v))


def load_by_gene(name, id_col):
    out = defaultdict(list)
    path = os.path.join(OUT_DIR, name)
    with open(path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["protein_sequence"]:
                out[row["gene_symbol"]].append(
                    (row[id_col], row["protein_sequence"]))
    return out


def main():
    enst = load_proteins("ensembl_transcripts_grch38.tsv", "ensembl_transcript_id")
    from lib_ids import load_refseq_protein_index
    refseq = load_refseq_protein_index(OUT_DIR, "GRCh38")
    gene_transcripts = load_by_gene("ensembl_transcripts_grch38.tsv",
                                    "ensembl_transcript_id")
    gene_transcripts_37 = load_by_gene("ensembl_transcripts_grch37.tsv",
                                       "ensembl_transcript_id")

    picks = {}
    for row in read_tsv(OVERRIDES):
        if row["enst_id"]:
            picks[row["current_gene_symbol"]] = row["enst_id"]

    variants = defaultdict(list)
    skipped = defaultdict(int)
    for row in read_tsv(ONCOKB_VARIANTS):
        change = (row.get("Protein Change") or "").strip()
        if not is_substitution(change):
            skipped[row["current_gene_symbol"]] += 1
            continue
        m = CHANGE_RE.match(change)
        if not m:
            continue
        variants[row["current_gene_symbol"]].append({
            "change": change,
            "ref_aa": m.group(1),
            "position": int(m.group(2)),
            "oncokb_enst": ((row.get("GRCh38 Isoform Versioned") or "").strip()
                            or (row.get("GRCh38 Isoform") or "").strip()),
            "oncokb_refseq": (row.get("GRCh38 RefSeq") or "").strip(),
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
            # OncoKB's transcript is the Ensembl one, always.
            source, source_seq = ens_id, enst.get(ens_id, "")
            if not source_seq:
                counts["unknown_source"] += len(group)
                for v in group:
                    detail.append((v, "unknown_source", None, ""))
                continue

            # Anchors for variants whose numbering does not follow that transcript:
            # other transcripts of the same gene, plus the RefSeq cross-reference.
            anchors = [(source, source_seq)]
            anchors += [(nm_id, refseq.get(nm_id, ""))] if nm_id else []
            # Both assemblies, GRCh37 first: OncoKB's numbering frequently follows the
            # older transcript even when a GRCh38 id is declared.
            for pool in (gene_transcripts_37, gene_transcripts):
                anchors += [(t, sq) for t, sq in pool.get(gene, []) if t != source]

            off_frame = 0
            anchors_used = set()
            for v in group:
                if hosts(source_seq, v):
                    anchor_id, anchor_seq = source, source_seq
                else:
                    found = next(((t, sq) for t, sq in anchors if hosts(sq, v)), None)
                    if found is None:
                        counts["unlocatable"] += 1
                        # Say what IS there and where the nearest matching residue sits,
                        # so a numbering offset can be recognised rather than guessed at.
                        here = (source_seq[v["position"] - 1]
                                if v["position"] <= len(source_seq) else "past the end")
                        near = [p for p in range(max(1, v["position"] - 3),
                                                 min(len(source_seq), v["position"] + 3) + 1)
                                if source_seq[p - 1] == v["ref_aa"]]
                        hint = (f"; nearest {v['ref_aa']} is at "
                                + ", ".join(f"p.{p} ({p - v['position']:+d})" for p in near)
                                if near else "")
                        detail.append((v, "unlocatable", None,
                                       f"{source} has {here} at p.{v['position']}, "
                                       f"not {v['ref_aa']}{hint}"))
                        continue
                    anchor_id, anchor_seq = found
                    anchors_used.add(anchor_id)
                    off_frame += 1

                if anchor_seq == pick_seq:
                    counts["preserved"] += 1
                    continue
                target = position_map(anchor_seq, pick_seq).get(v["position"])
                suffix = "" if anchor_id == source else f" [located via {anchor_id}]"
                if target is None:
                    counts["lost"] += 1
                    detail.append((v, "lost", None,
                                   f"{v['ref_aa']}{v['position']} has no counterpart "
                                   f"in {pick}{suffix}"))
                elif target != v["position"]:
                    counts["shifted"] += 1
                    detail.append((v, "shifted", target,
                                   f"{v['ref_aa']}{v['position']} -> "
                                   f"{pick_seq[target - 1]}{target}{suffix}"))
                else:
                    counts["preserved"] += 1

            if off_frame:
                counts["frame_off"] += off_frame
                used = sorted({a for a in anchors_used if a != source})
                frame_notes.append(
                    f"OncoKB lists {source} ({len(source_seq)} aa) as this gene's "
                    f"transcript, but {off_frame} of its {len(group)} protein changes do "
                    f"not match that sequence at the position given"
                    + (f"; they match {', '.join(used)} instead" if used else "")
                    + ". Those were located on the matching sequence and then mapped onto "
                    "the chosen transcript")

        bad = counts["shifted"] + counts["lost"] + counts["unlocatable"]
        for key in ("preserved", "shifted", "lost", "mismatch", "unknown_source",
                    "frame_off", "unlocatable"):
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
            "frame_off": counts["frame_off"],
            "unlocatable": counts["unlocatable"],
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
    print(f"excluded as non-substitution alterations (fusions, splice sites, ranges, "
          f"splice-variant names): {sum(skipped.values())}")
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
