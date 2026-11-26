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
                        base, versions, latest = line.rstrip("\n").split("\t")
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
