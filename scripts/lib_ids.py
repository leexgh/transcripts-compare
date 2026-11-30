#!/usr/bin/env python3
"""Shared transcript-id helpers: parsing, and completing a bare id with its version.

The isoform lists mix versioned and unversioned ids, and a RefSeq version change can mean
a different protein, so a completed version is never presented as if it were recorded.
Markers, per the agreed convention:

  ''   the version was recorded in the source file, or was borrowed within GRCh37
       (borrowing inside GRCh37 is treated as safe and goes unmarked by request)
  '*'  completed for a GRCh38 id, either from Ensembl 111 or borrowed from a sibling list
  '!'  no candidate version existed anywhere, so the version carried by the assembly's
       own RefSeq annotation release was used -- GRCh37.p13 (Annotation Release 105) or
       GRCh38.p14 (Annotation Release 110), the releases this pipeline is built against.
       Each release carries exactly one version per accession, so this is that release's
       version rather than an arbitrary newest. It is still a guess rather than a borrow,
       so it is marked on both assemblies: a RefSeq version bump can change the protein,
       and a comparison involving a '!' id should be read with that in mind.

Borrowing alone is not enough on its own: across the combined gene panels, 82 bare RefSeq
ids have two or more competing versions in sibling columns. Intersecting the candidates
with the versions that actually exist in the assembly's RefSeq GFF resolves 79 of those 82.
"""
from __future__ import annotations

import os
import pickle
import re
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FILES = os.path.join(ROOT, "files")

ENSEMBL_VERSION_MAPS = {
    "GRCh37": os.path.join(FILES, "input", "Homo_sapiens.GRCh37.87.gtf.version_map"),
    "GRCh38": os.path.join(FILES, "input", "Homo_sapiens.GRCh38.111.gtf.version_map"),
}
REFSEQ_VERSION_INDEX = {
    "GRCh37": os.path.join(FILES, "output", "refseq_versions_grch37.tsv"),
    "GRCh38": os.path.join(FILES, "output", "refseq_versions_grch38.tsv"),
}

MARK_NONE = ""
MARK_COMPLETED = "*"
MARK_GUESSED = "!"

# Named so the marks can explain themselves wherever they are displayed.
REFSEQ_RELEASE = {
    "GRCh37": "RefSeq GRCh37.p13 (Annotation Release 105)",
    "GRCh38": "RefSeq GRCh38.p14 (Annotation Release 110)",
}
ENSEMBL_RELEASE = {"GRCh37": "Ensembl 87", "GRCh38": "Ensembl 111"}

TRANSCRIPT_RE = re.compile(r"^(ENST\d+|[NX][MR]_\d+)(?:\.(\d+))?$")
NULLS = {"", "na", "n/a", "none", "null", "nan", "false", "true", "."}


def clean(value):
    if value is None:
        return ""
    v = str(value).strip()
    return "" if v.lower() in NULLS else v


def split_id(transcript_id):
    """('ENST00000123', 4) or ('ENST00000123', None); (None, None) if not a transcript id."""
    m = TRANSCRIPT_RE.match(clean(transcript_id))
    if not m:
        return None, None
    return m.group(1), int(m.group(2)) if m.group(2) else None


def is_ensembl(base_id):
    return bool(base_id) and base_id.startswith("ENST")


class VersionResolver:
    """Completes bare transcript ids, recording how each version was obtained."""

    def __init__(self):
        self._ensembl = {}
        self._refseq = {}
        # bare RefSeq id -> versions seen in the isoform lists of that assembly
        self.borrowable = defaultdict(lambda: defaultdict(set))
        # bare RefSeq id -> version preferred because the clinical list uses it
        self.preferred = defaultdict(dict)
        self.stats = defaultdict(int)

    # ---- reference data -------------------------------------------------
    def ensembl_versions(self, assembly):
        if assembly not in self._ensembl:
            path = ENSEMBL_VERSION_MAPS.get(assembly)
            if path and os.path.exists(path):
                with open(path, "rb") as fh:
                    self._ensembl[assembly] = pickle.load(fh)
            else:
                self._ensembl[assembly] = {}
        return self._ensembl[assembly]

    def refseq_versions(self, assembly):
        if assembly not in self._refseq:
            index = {}
            path = REFSEQ_VERSION_INDEX.get(assembly)
            if path and os.path.exists(path):
                with open(path, encoding="utf-8") as fh:
                    next(fh, None)
                    for line in fh:
                        # 4th column (release provenance) is informational
                        base, versions, latest = line.rstrip("\n").split("\t")[:3]
                        index[base] = (
                            {int(v) for v in versions.split(",") if v},
                            int(latest),
                        )
            self._refseq[assembly] = index
        return self._refseq[assembly]

    # ---- candidate registration ----------------------------------------
    def register(self, transcript_id, assembly, is_clinical=False):
        """Record a versioned id so its version can be borrowed by bare siblings."""
        base, version = split_id(transcript_id)
        if not base or version is None or is_ensembl(base):
            return
        self.borrowable[assembly][base].add(version)
        if is_clinical:
            self.preferred[assembly][base] = version

    def register_all(self, rows, columns, assembly, clinical_columns=()):
        for row in rows:
            for col in columns:
                for token in re.split(r"[;,|\s]+", clean(row.get(col))):
                    self.register(token, assembly, is_clinical=col in clinical_columns)

    # ---- resolution -----------------------------------------------------
    def resolve(self, transcript_id, assembly):
        """-> (completed_id, marker). Unparseable or unknown ids come back unchanged."""
        raw = clean(transcript_id)
        base, version = split_id(raw)
        if not base:
            return raw, MARK_NONE
        if version is not None:
            self.stats["already versioned"] += 1
            return f"{base}.{version}", MARK_NONE

        mark = MARK_COMPLETED if assembly == "GRCh38" else MARK_NONE

        if is_ensembl(base):
            found = self.ensembl_versions(assembly).get(base)
            if found:
                self.stats[f"ensembl completed from reference ({assembly})"] += 1
                return f"{base}.{found}", mark
            self.stats[f"ensembl not in reference ({assembly})"] += 1
            return base, MARK_NONE

        # Borrowing from a sibling list comes first. The reference GFF only breaks ties
        # and backstops: it holds a single, current version per transcript, which is
        # usually newer than the version these lists recorded, so gating on it would
        # reject almost every legitimate borrow.
        index = self.refseq_versions(assembly)
        entry = index.get(base)
        candidates = self.borrowable[assembly].get(base, set())

        if len(candidates) == 1:
            self.stats[f"refseq borrowed ({assembly})"] += 1
            return f"{base}.{next(iter(candidates))}", mark
        if len(candidates) > 1:
            # Siblings disagree. Prefer a version the assembly actually carries, then
            # the clinical list's choice, then the newest recorded.
            in_reference = candidates & entry[0] if entry else set()
            if len(in_reference) == 1:
                self.stats[f"refseq borrowed, tie broken by reference ({assembly})"] += 1
                return f"{base}.{next(iter(in_reference))}", mark
            pool = in_reference or candidates
            chosen = self.preferred[assembly].get(base)
            if chosen not in pool:
                chosen = max(pool)
            self.stats[f"refseq borrowed, tie broken by preference ({assembly})"] += 1
            return f"{base}.{chosen}", mark
        if entry:
            # Nothing to borrow: use the version the assembly's reference carries.
            self.stats[f"refseq latest from reference ({assembly})"] += 1
            return f"{base}.{entry[1]}", MARK_GUESSED
        self.stats[f"refseq unresolved ({assembly})"] += 1
        return base, MARK_NONE

    def resolve_marked(self, transcript_id, assembly):
        """Same as resolve(), but returns one display string with the marker appended."""
        completed, mark = self.resolve(transcript_id, assembly)
        return f"{completed}{mark}" if completed else completed

    def report(self, prefix="  "):
        for key in sorted(self.stats):
            print(f"{prefix}{key:<48} {self.stats[key]}")


class ProteinIndex:
    """Protein sequences keyed by the FULL versioned transcript id.

    Keying on the bare accession is wrong and silently destroys the differences this tool
    exists to find. A RefSeq version bump can change the protein: MYD88's NM_002468.4 is
    309 aa with L at 265, while NM_002468.5 is 296 aa with L at 252 -- the exact 13-residue
    shift the curator recorded as "L265P would become L252P". Collapsing both to
    "NM_002468" made the clinical and GRCh38 transcripts look identical.

    Across the prebuilt tables 1,643 GRCh37 and 1,760 GRCh38 RefSeq accessions carry more
    than one version with a different protein, so this is systematic rather than isolated.
    Ensembl tables carry one version per accession and are unaffected.

    Lookup takes the exact version when it is known. A bare id falls back to the newest
    version on record, and the fallback is counted so it can be reported rather than
    assumed harmless.
    """

    def __init__(self):
        self.by_version = {}          # "NM_002468.4" -> sequence
        self._by_base = defaultdict(dict)   # "NM_002468" -> {4: seq, 5: seq}
        self.gene_of = {}             # "NM_002468.4" -> gene symbol
        self.fallbacks = 0
        self.misses = 0
        self.conflicts = []

    def add(self, transcript_id, sequence, gene=""):
        base, version = split_id(transcript_id)
        if not base:
            return
        key = f"{base}.{version}" if version is not None else base
        self.by_version[key] = sequence
        self.gene_of[key] = gene
        if version is not None:
            self._by_base[base][version] = sequence

    def get(self, transcript_id, default=""):
        base, version = split_id(transcript_id)
        if not base:
            return default
        if version is not None:
            found = self.by_version.get(f"{base}.{version}")
            if found is not None:
                return found
        versions = self._by_base.get(base)
        if not versions:
            self.misses += 1
            return self.by_version.get(base, default)
        self.fallbacks += 1
        return versions[max(versions)]

    def has_exact(self, transcript_id):
        base, version = split_id(transcript_id)
        return version is not None and f"{base}.{version}" in self.by_version

    def versions_of(self, base_id):
        return dict(self._by_base.get(base_id, {}))


    def load(self, path, id_column, prefer=True):
        """Add a table. prefer=False only fills gaps, leaving existing entries alone."""
        import csv as _csv
        _csv.field_size_limit(10_000_000)
        if not os.path.exists(path):
            return self
        with open(path, encoding="utf-8") as fh:
            for row in _csv.DictReader(fh, delimiter="\t"):
                tid = row[id_column]
                sequence = row.get("protein_sequence") or ""
                base, version = split_id(tid)
                if not base:
                    continue
                key = f"{base}.{version}" if version is not None else base
                existing = self.by_version.get(key)
                if existing:
                    if sequence and existing and sequence != existing:
                        self.conflicts.append((key, len(existing), len(sequence)))
                    if not prefer and existing:
                        continue
                    if prefer and not sequence:
                        continue
                self.add(tid, sequence, row.get("gene_symbol", ""))
        return self


def load_protein_index(path, id_column):
    """Build a ProteinIndex from one of the files/output/*_transcripts_*.tsv tables."""
    return ProteinIndex().load(path, id_column)


def load_refseq_protein_index(out_dir, assembly=None):
    """RefSeq proteins, assembled from every available source in order of reliability.

    A RefSeq accession.version names one transcript sequence. Which assembly it happens to
    be annotated on does not change the protein it encodes, so there is one correct answer
    per accession.version and the assembly argument is accepted only for call-site clarity.

    Order matters and is evidence-based. The GRCh38 table is loaded first because where the
    two tables disagree, GRCh38 is right: all 14 disagreements were checked against the
    GenBank record at NCBI and GRCh38 matched in 14 of 14 (ERN2 NM_033266.3 926 aa not 974,
    FNDC5 NM_153756.2 212 aa not 137, PELP1 NM_014389.2 1180 aa not 1130, and so on). The
    GRCh37 table looks to have been translated from the GRCh37 genome, so it inherits
    assembly defects that GRCh38 fixed. The GRCh37 table additionally carries 8
    accession.versions on more than one row with different sequences; GRCh38 carries none.

    GRCh37 then fills accessions GRCh38 never had, and the NCBI archive fills versions no
    local release carries at all.
    """
    index = ProteinIndex()
    index.load(os.path.join(out_dir, "refseq_transcripts_grch38.tsv"),
               "refseq_transcript_id")
    index.load(os.path.join(out_dir, "refseq_transcripts_grch37.tsv"),
               "refseq_transcript_id", prefer=False)
    # Versions no local release carries, pulled from NCBI by
    # scripts/fetch_archived_refseq.py. Without these the nearest version is substituted,
    # which for EP400's NM_015409.3 differs from .5 by a residue.
    index.load(os.path.join(os.path.dirname(out_dir), "annotations", "refseq_archive",
                            "archived_refseq_proteins.tsv"),
               "refseq_transcript_id", prefer=False)
    return index
