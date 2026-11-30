# Things to double check

Open questions where the pipeline makes a decision that should be confirmed against
reality before the output is trusted for anything clinical.

---

## 1. Baitset: partial exon coverage is treated as full coverage

**What the pipeline does now:** nothing. All baitset warnings were removed, and an exon
that any probe touches is treated as covered.

**Why this needs checking:** the supplied file is `xgen-exome-hyb-panel-v2-probes-hg38.bed`,
which lists 415,115 probes of exactly 120 bp spaced roughly 210 bp apart. Probe footprints
therefore do not tile the region they capture. Measured against the coding exons of all 882
canonical GRCh38 picks, using strict footprints with no padding:

| | coding exons |
|---|---|
| fully under a probe | 8,627 |
| partially under a probe | 3,222 |
| **no probe at all** | **34** |

Treating partial as covered is sound for small exons, because capture pulls in fragments
reaching past each probe. It is *not* obviously sound for large exons, where a probe at one
end cannot reach the other. Of the 3,222 partial exons, 1,566 are under 200 bp, 1,225 are
200-500 bp, and **431 are over 500 bp**.

**Examples to check against real coverage data** — these are the largest discrepancies, so
if partial really does mean covered, these are where it would show:

| gene | transcript | exon size | under a probe | untiled |
|---|---|---|---|---|
| IRS2 | ENST00000375856 | 4,012 bp | 62% | ~1,511 bp |
| MN1 | ENST00000302326 | 3,781 bp | 60% | ~1,520 bp |
| ARID1B | ENST00000636930 | 1,791 bp | 60% | ~711 bp |
| ZNRF3 | ENST00000385041 | 1,752 bp | 62% | ~672 bp |
| AR | ENST00000374690 | 1,616 bp | 57% | ~699 bp |
| TERT | ENST00000310581 | 1,354 bp | 62% | ~522 bp |
| BCR | ENST00000305877 | 1,279 bp | 63% | ~469 bp |
| ARID1A | ENST00000324856 | 1,137 bp | 62% | ~429 bp |
| MAFB | ENST00000373313 | 972 bp | 63% | ~363 bp |
| SH2B3 | ENST00000341259 | 732 bp | 64% | ~264 bp |

Pull real per-base coverage for a few of these from sequenced samples. If the untiled
middle of IRS2's and MN1's large exons is covered in practice, the current behaviour is
right and nothing changes. If it is not, those regions are blind spots and the warning
should come back for large exons only.

**Also worth checking:** the 34 coding exons with no probe over them at all. Those are
unambiguous — nothing in them can be called regardless of capture reach.

**What would settle it entirely:** IDT's `xgen-exome-hyb-panel-v2-targets-hg38.bed`. The
targets file states the intended capture region directly, so no inference from probe
spacing is needed.

---

## 2. The GRCh37 protein table is wrong where it disagrees with GRCh38

`files/output/refseq_transcripts_grch37.tsv` and `..._grch38.tsv` both carry entries for
the same accession.versions. A RefSeq accession.version names one transcript, so the
protein should not depend on the assembly. Two separate defects were found, both on the
GRCh37 side:

**8 accession.versions appear on more than one row of the GRCh37 table with different
sequences** (GRCh38 has none): MRGPRE NM_001039165.2 (311/312 aa), BHLHE23 NM_080606.3
(225/241), MDGA2 NM_001113498.2 (1025/0), SEPTIN1 NM_052838.4 (372/0), FNDC5 NM_001171940.1
(106/181) and NM_153756.2 (137/212), PELP1 NM_014389.2 (1130/0), PPP2R2B NM_181674.2
(443/509).

**14 accession.versions disagree between the two tables**, and every one was checked
against the GenBank record at NCBI:

| accession.version | gene | NCBI | GRCh37 table | GRCh38 table |
|---|---|---|---|---|
| NM_033266.3 | ERN2 | 926 | 974 ✗ | 926 ✓ |
| NM_014389.2 | PELP1 | 1180 | 1130 ✗ | 1180 ✓ |
| NM_153756.2 | FNDC5 | 212 | 137 ✗ | 212 ✓ |
| NM_001113498.2 | MDGA2 | 956 | 1025 ✗ | 956 ✓ |
| NM_181674.2 | PPP2R2B | 509 | 443 ✗ | 509 ✓ |
| NM_172206.1 | CAMKK1 | 532 | 505 ✗ | 532 ✓ |
| NM_018658.2 / NM_170741.2 | KCNJ16 | 453 | 418 ✗ | 453 ✓ |
| NM_001202404.1 | ALDH7A1 | 475 | 502 ✗ | 475 ✓ |
| NM_030919.2 | FAM83D | 585 | 615 ✗ | 585 ✓ |
| NM_052838.4 | SEPTIN1 | 414 | 372 ✗ | 414 ✓ |
| NM_080606.3 | BHLHE23 | 241 | 225 ✗ | 241 ✓ |
| NM_015653.4 | RIBC2 | 382 | 377 ✗ | 382 ✓ |
| NM_001171940.1 | FNDC5 | 181 | 106 ✗ | 181 ✓ |

**GRCh38 is correct in 14 of 14.** The pattern suggests the GRCh37 table was translated
from the GRCh37 genome rather than taken from the transcript record, so it inherits
assembly defects that GRCh38 later fixed.

**Handled:** the RefSeq protein index now loads GRCh38 first, falls back to GRCh37 only for
accessions GRCh38 never had, and finally to records fetched from NCBI. Nothing to do unless
you want the GRCh37 table itself regenerated.

---

## 3. RefSeq versions no local release carries — resolved

Four accession.versions were named by an isoform list but present in none of the releases
on disk. All four are now fetched from NCBI by `scripts/fetch_archived_refseq.py` and
cached under `files/annotations/refseq_archive/`:

| accession.version | gene | protein | would have been substituted with | consequence |
|---|---|---|---|---|
| NM_000038.4 | APC | 2843 aa | NM_000038.6 (2843 aa) | none, identical |
| NM_015409.3 | EP400 | 3122 aa | NM_015409.5 (3123 aa) | **1 residue off** |
| XM_005253858.3 | SETD1B | 1966 aa | — | was reported withdrawn |
| XM_011521429.1 | NUTM1 | 1132 aa | — | was reported withdrawn |

No version-substitution warnings remain.

---

## 4. The three genes whose OncoKB variants cannot be placed

See `docs/DECISIONS.md` section D3. After the version-aware fix, WT1 resolves and only
**MYD88 (7 variants, including L265P) and AR (F876L)** remain unplaceable. MYD88 is already
a known open question in the curator notes; AR's is the polyglutamine-tract numbering.
