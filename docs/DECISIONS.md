# Problems found and decisions made

Everything here needs a human check. Each entry says what was found, what was done, and
what alternative was available but not applied.

---

## A0. The worst bug, found late: transcript versions were being dropped

Every protein lookup keyed its dictionary on the bare accession
(`seqs[row[id].split(".")[0]] = …`), and the protein-difference cache did the same. A
RefSeq version bump can change the protein, so this silently destroyed exactly the
differences the tool exists to surface.

MYD88 is the case that exposed it. `NM_002468.4` (GRCh37, the clinical transcript) is
**309 aa with L at 265**; `NM_002468.5` (GRCh38) is **296 aa with L at 252**. Collapsed to
one key, the clinical protein was overwritten and the comparison reported **0 differences**
— against a curator note that reads *"To use the GRCh38 transcript L265P would become
L252P"*.

Scale: 1,643 GRCh37 and 1,760 GRCh38 RefSeq accessions carry multiple versions with
different proteins. Within the 907-gene universe, 25 genes were affected, including MYD88,
NTHL1, TAP1, WT1, ETNK1, WHR1, CCN6, RYBP, TET3, CRLF2, BCORL1, MRTFA and RBM10.

**Fixed** by a shared `ProteinIndex` keyed on the full versioned id (`lib_ids.py`), applied
across every script, with pair-diff keys versioned on both sides in the data and in the
front end. A `sameTranscript()` helper replaced accession comparison in the UI, where
matching on the accession alone had also been returning the wrong assembly's record.

Verified against the curator notes, which the pipeline now reproduces independently:

| gene | computed | curator note |
|---|---|---|
| MYD88 | 13 | "L265P would become L252P" |
| WT1 | 5 | "+5 shift to variants in GRCh38" |
| NF1 | 21 | "+21bp shift to variants in GRCh38" |
| ATRX / BRCA2 / PMS2 / HNF1A / TEK | 1 each | "except Q929" / "except V2466" / "position 541" / "position 560" / "except P346" |

Before the fix MYD88, WT1, NF1 and TAP1 all read 0.

Two follow-on corrections came from the same investigation. RefSeq protein indexes are now
**backfilled across assemblies**, since an accession.version encodes the same protein
either way — that resolved 22 of 27 "version not in this assembly" cases. And the RefSeq
version index now scans **every release on disk** (GRCh37 p13 genomic, p13 and p10
top_level, GRCh38 p14 and p12) rather than one per assembly, because GRM1's NM_000838.3,
SETD1B's NM_015048.1 and TET3's NM_144993.1 exist only in the older top_level files. Those
three were being reported as withdrawn when they are merely superseded. Withdrawn
transcripts fell from 11 to 3, and genes carrying any warning from 49 to 24.

---

## A0b. The same bug in the exon models, found by looking at the tracks

Keying on the accession was fixed for proteins first; the **exon models** were still looked
up the same way. The question that exposed it: MYD88's `NM_002468.4` and `ENST00000396334.3`
encode the identical 309 aa protein, so why were they drawn at different lengths?

Because `NM_002468.4` was being drawn with `NM_002468.5`'s structure — 40 bp of 5' UTR and
an 891 bp CDS (296 aa) against the 184 bp and 930 bp (309 aa) that are actually its own.
The track, the UTR and CDS figures, the codon count and the baitset and ClinVar counts all
described a different transcript than the protein did.

Three causes, all fixed:

1. **Ensembl model rows carried unversioned ids.** Ensembl splits the id across
   `transcript_id` and `transcript_version`; only the first was written out. Every
   exact-version lookup therefore missed and "recovered" by substituting another version —
   1,879 Ensembl transcripts were marked as substituted when the model was in fact their
   own. Ids are now joined into the full `ENST00000477973.2` form.

2. **Only one release was read per assembly.** A release holds only the versions current
   when it was cut. NCBI re-annotated GRCh37.p13 with a later annotation release, so the
   GCF file carries `NM_002468.5` while the *original* p13 release — the one the clinical
   lists were written against — carries `.4`. The builder now reads a primary release plus
   backfills (GRCh37: p13 current, p13 original, p10; GRCh38: p14, p12; Ensembl 111 then
   116), consulting a backfill only for versions the primary lacks, and records which
   release each model came from in a new `release` column, shown on the gene page.
   **1,147 transcripts** now get their own model instead of a substitute — 638 of the
   GRCh37 ones come from the original p13 release, which says plainly that the clinical
   lists were curated against it.

3. **Annotation summaries were keyed by accession too.** ClinVar, baitset and germline
   counts are computed per exon model, so with several versions modelled, whichever row
   sorted last decided the counts shown for all of them. Now keyed by exact version, with
   the accession only as a fallback. The same latent hazard in `verify_rule_order.py` and
   `audit_canonical_picks.py` was made deterministic (highest numeric version wins; string
   order had put `ENST…9` above `ENST…10`).

Result: transcripts drawn with a substituted model fell from **2,553 to 26**, and those
where the substitute encodes a *different protein* from **21 to 3**. MYD88's `NM_002468.4`
and `ENST00000396334.3` are now byte-identical in geometry, as they should be.

**The 3 that remain cannot be fixed from the files here**, and their warning now says so
rather than claiming no model exists:

| transcript | slot | drawn as | why |
|---|---|---|---|
| `NM_015409.3` (EP400) | GRCh37 | `.5`, 3123 aa vs 3122 | predates every release on disk |
| `NM_012234.5` (RYBP) | GRCh38 | `.7`, 218 aa vs 228 | version only ever annotated on GRCh37 |
| `NM_002528.5` (NTHL1) | GRCh38 | `.7`, 304 aa vs 312 | version only ever annotated on GRCh37 |

The last two are a curation artefact worth a look: `isoform_overrides_at_mskcc_grch38.txt`
pairs a GRCh38 ENST with a RefSeq version that only existed on GRCh37. Across both builds,
**58 GRCh37 and 133 GRCh38 named versions** have no release here that carries them; the
builder now lists them.

**Not applied:** fetching the missing versions' genomic annotation from NCBI. The archived
GenBank records give transcript-coordinate features only, so placing them on the genome
would mean aligning them — a different kind of work, and for three transcripts the honest
warning is worth more than a derived model.

### A0c. Models that disagree with their own protein record

Separately from substitution, four transcripts are modelled from the release that
annotates that exact version, and the model still spells a different number of residues
than the protein record: `NM_022148.2` (CRLF2, 263 aa modelled vs 371 recorded — CRLF2 is
pseudoautosomal and its GRCh37 alignment is truncated), `NM_012234.5` (RYBP, 218 vs 228,
and `.7` does the same), and off-by-one stop-codon differences in `ENST00000602836.1`
(BIVM-ERCC5) and `ENST00000383070.1` (SRY). These now carry a `model_protein_disagreement`
warning: genomic and protein positions may not correspond for them.

**RYBP is resolved, and neither number is wrong.** It is not version specific:
`NM_012234` `.5`, `.6` and `.7` share the same four coding blocks (657 bp) and the same
`NP_036366.3`, so the clinical interval_list's coordinates cannot identify a version.
RefSeq marks the chr3 annotation `partial=true` with `end_range=72446623,.` -- the CDS is
5'-incomplete -- and its published alignment begins at **transcript base 214**, so mRNA
bases 1-213, containing the start codon and the first 10 codons, are not placed on the
reference at all ("aligns at 95% coverage"). Assembling the four genomic CDS blocks gives
657 bp translating to 218 aa, which is exactly `NP_036366.3` residues **11-228**; the
missing N-terminus is `MTMGDKKSPT`. The genome just 5' of the annotated start reads
`SLFPHSPLLG`, unrelated. The gene's "2 non-frameshifting indels" (`Gap=M536 I1 M1191 I3
M2314`) are 4 bases in the 3' UTR and do not affect the protein. The genome-anchored view
gives 218 coding residues, the transcript translates to 228 aa, and both are correct
answers to different questions.

SRY was a different story and is now fixed -- see A0e, an overlapping stop codon counted
twice rather than a real conflict.

---

## A0f. Equal-length proteins are mapped residue-for-residue

Positions are carried between transcripts through `difflib.SequenceMatcher` matching
blocks, and a position sitting **on** a substitution has no block -- so it was reported as
having no counterpart at all.

HLA-A is the case. `NM_001242758.1` and `ENST00000376809` are not different isoforms;
they are different **alleles** of one 365 aa protein, 15 substitutions apart, all in the
peptide-binding groove. Cancer hotspot `L180` lands on one of them, so it was called lost
on the clinical transcript. The dense cluster also threw the local alignment off, mapping
A 174 to B 176 and A 181 to B 180 where the correct mapping is plainly the identity.

`mapped_position` now prefers identity when the two sequences are the same length **and**
identity explains at least as many residues as the block alignment does. The tie-break
matters: a pair whose equal length comes from compensating indels still goes through
SequenceMatcher.

Lost placements fell from 46 to **43**. The three recovered are all reference-allele
differences at exactly the annotated residue, and two are ones the curators had already
noticed:

| gene | annotation | anchor vs transcript | difference |
|---|---|---|---|
| HLA-A | hotspot `L180` | `ENST00000376809.10` -> `NM_001242758.1` | 15 subs, incl. **180 L->R** |
| BRCA2 | OncoKB `V2466A` | `ENST00000380152.3` -> `NM_000059.3` | 1 sub: **2466 V->A** (*"except V2466"*) |
| PMS2 | OncoKB `K541E` | `ENST00000265849.12` -> `NM_000535.5` | 1 sub: **541 K->E** (*"position 541"*) |

The codon is kept and keeps its number, and a `reference_allele_difference` note says the
residue differs -- it is the interesting part, not an error. The note is deliberately
narrow: it fires only where the anchor really does carry the named residue at that codon
and the candidate is the same length. A general residue comparison fired **73** times
across 20 genes, re-reporting every case where OncoKB's own numbering disagrees with its
declared transcript (which has its own warning) and lighting up all of a gene's
transcripts at once.

The other 43 losses are genuine: WHR1's removed exon 1, RAD51D's 328 -> 216 aa truncation
(22), NTRK3 839 -> 612, PTPN1 435 -> 362, KRAS's 4A/4B split, RBM10, and AKR7L, whose two
transcripts carry no protein sequence at all -- that last one is "not evaluable" being
reported as "lost", a separate defect still open.

**Caught during the change:** the collector shadowed `wanted`, the gene-filter set the
main loop tests with `if gene not in wanted: continue`. Rebinding it to a single-character
residue made every gene after the first fail that test, and the build wrote **1 gene of
907** while exiting 0. Third time a shadowed name has caused a silent miscompile in this
file.

---

## A0g. A reference-allele difference is still a change, and is tagged as one

A0f stopped calling HLA-A's `L180` lost, but then it counted as *preserved* -- the codon
number is unchanged -- so the gene lost its tag entirely. That is the wrong end of the
stick: switching to `NM_001242758.1` does change something about that hotspot, just not
its number.

The per-transcript profile now has **four exclusive buckets**,
`[preserved, shifted, lost, allele]`. "allele" keeps the codon number but carries a
different residue there. It is tagged under the existing **Hotspot shift** / **OncoKB
shift** labels, appears in the gene table, in the top-of-page summary, and in the
comparison table, with wording that says which it is:

* tag -- *"Cancer hotspots sit at the same codon but carry a different reference residue
  on A"*
* summary -- *"A has a different residue there · B keeps it"*
* table -- *"1 different residue of 1"*

Three genes are affected: HLA-A (hotspot `L180`), BRCA2 (`V2466A`) and PMS2 (`K541E`).
The Annotation filters use the same condition, so a filtered row always carries its tag.
Invariant re-checked: "on transcript" now equals preserved + shifted + allele across all
7,230 transcript/annotation pairs.

## A0h. AKR7L had no protein at all, and needed no download

Eight of the remaining "lost" placements were AKR7L's four cancer hotspots on two
transcripts, and the cause was not a lost position but **no protein sequence to measure
against** -- "not evaluable" reported as "lost".

`ensembl_transcripts_{grch37,grch38}.tsv` come from `pipeline/build_gene_set.py`, which
walks a 19k-gene `gene_set.tsv`. The visualiser's universe is assembled from the isoform
lists *afterwards*, so a gene that entered through one of those lists but is absent from
`gene_set.tsv` gets no row at all. AKR7L is `polymorphic_pseudogene` on GRCh37 and
`protein_coding_LoF` on GRCh38, so it never made the gene set -- yet Genome Nexus and the
MSKCC GRCh38 list both name its transcripts, and four hotspots sit on them.

Both proteins were **already in the Ensembl pep FASTA on disk**; the tables simply never
looked. `scripts/backfill_ensembl_proteins.py` appends rows for any universe gene missing
from the tables, reading the GTF for ENST->ENSP and the pep FASTA for the sequence.
Nothing is downloaded and rerunning is a no-op.

Recovered: `ENST00000420396.2` 153 aa and `ENST00000429712.5` 331 aa (plus
`ENST00000457194` on both builds). Both check out against their own models --
462 bp = 3 x (153 + 1) and 996 bp = 3 x (331 + 1).

AKR7L now reads honestly: the GRCh37 transcript holds all four hotspots at their curated
numbers, and the 331 aa GRCh38 transcript shifts every one of them by +178 -- a real
finding that was invisible while the gene had no protein.

Lost placements fell from 43 to **35**. The five universe genes still absent from the
Ensembl tables -- H3P6, MIR17HG, RMRP, TMSB4XP8, MAP3K14 -- have no CDS in those releases,
so there is nothing to recover and no protein is the right answer. Of the 18 app
transcripts with no protein, AKR7L's two were the only ones that have a CDS.

---

## A0d. Shift is measured against the GRCh37 curated location

Changed on request, replacing the earlier A -> B movement metric. The question the gene
page answers is now fixed rather than relative: **against the location GRCh37 OncoKB and
GRCh37 cancer hotspots give, how many annotations would need a new position number if this
transcript were the one in use?** Each of A and B gets its own count against that one
baseline, so the two columns are directly comparable and neither depends on the other.

What changed:

* OncoKB variants are anchored on OncoKB's **GRCh37 declared isoform**, not on whichever
  build's transcript happened to carry the residue (GRCh38 was tried first before).
* The canonical cancer hotspot set per gene is now the **GRCh37** file. GRCh38 is used
  only for genes the GRCh37 file does not cover — in practice, none.
* Where OncoKB writes one variant twice, once per numbering frame, the **GRCh37-numbered
  record is the survivor** of the merge, so the name shown and the baseline agree. MYD88
  now reads `L265P` with `L252P` as its alias, not the other way round.
* The dual-numbering note was removed. It is no longer informative: both names describe
  one variant at one baseline.

Verified: all **8,256** OncoKB records whose GRCh37 declared transcript is in the gene's
transcript set sit at exactly that transcript's codon, so the baseline really is GRCh37's
numbering. Every gene has a GRCh37 OncoKB isoform and GRCh37 hotspot coverage, so nothing
falls back to GRCh38. Transcripts with identical proteins now always get identical counts
(**0** disagreements across 907 genes), and only 13 transcripts lose an annotation
outright.

MYD88 reads: A `NM_002468.4` (309 aa) *all 8 unchanged*, B `ENST00000650905.2` (296 aa)
*8 renumbered of 8*. CIC's nine hotspots are anchored at their GRCh37 numbers (R202, R215,
R1512, R1515 …) and all nine renumber onto the 2,517 aa GRCh38 transcript with **none
lost** — the two previously reported as lost were an artefact of taking GRCh38 as the
baseline.

**Note for review:** the gene *table* still tags genes by the A <-> B difference, which is
a different question ("does switching change anything") from the gene page's fixed
baseline. For a GRCh38-vs-GRCh38 pair the table shows no shift while the gene page shows a
count on both sides. Both are correct; say the word if the table should use the GRCh37
baseline too.

---

## A0e. An overlapping stop codon was counted twice

`build_transcript_models.py` folds Ensembl's separate `stop_codon` feature into the CDS so
`cds_length` means the same thing as RefSeq's. It then summed the intervals without
merging them. Ensembl normally places `stop_codon` ADJACENT to the CDS, but SRY's GRCh37
transcripts put it INSIDE:

```
CDS        2,655,030 - 2,655,644   (615 bp)
stop_codon 2,655,030 - 2,655,032   ← the first 3 bp of that same CDS
```

so those 3 bases were counted twice. `exonic_length` now merges before summing.

Scope: exactly 2 transcripts, both SRY, both GRCh37 Ensembl, both +3 bp; zero on GRCh38.
`ENST00000383070.1` 618 -> 615 bp (204 aa, matching its protein record) and
`ENST00000534739.2` 501 -> 498 bp (165 aa). Both now satisfy cds = 3 x (aa + 1), and SRY's
`model_protein_disagreement` warning -- *"codes for 205 aa but its protein record is
204 aa"* -- is gone, since it was this double-count all along. `cds_start`/`cds_end` use
min/max so the drawn track was never affected; only `CDS length (bp)` and `Codon count`
were inflated.

### Every protein length checked against Ensembl Tark

**3,595 of 3,597** transcript protein lengths in the bundle match Tark exactly, queried
per (accession.version, assembly) through `api/transcript` -> `api/translation`. The 2
Tark does not carry are `APC NM_000038.4` and `EP400 NM_015409.3`, the archived versions
fetched from NCBI directly; no mismatches.

Worth recording because it settles a related question: a protein length is a property of
the sequence record, not of the coordinates, so **liftover cannot change it**. Tark returns
the same length for both assemblies on every transcript that exists in both. What liftover
does perturb is the drawn geometry: 6 transcripts (ARFRP1, PRB3, RECQL4, MAP3K14, GTF2I,
CCNQ) have a 1-3 bp chain indel inside one exon, so the lifted interval is that much longer
or shorter than the original. Sub-pixel, and not fixable without realignment.

### The clinical interval_list counts the stop codon as a residue

`files/annotations/refFlat.canonical_all_coding_exons_aa.interval_list` labels each coding
exon `GENE:accession:exonN:cdsFrom-cdsTo:aaFrom-aaTo`, and its aa column is `ceil(cds/3)`
over a CDS that **includes the terminator**. BRAF is therefore listed as aa 1-767 where the
protein is 766 aa.

Evidence: the last three bases of the CDS span, read in the transcript's orientation, are a
stop codon in **399 of 400** randomly sampled transcripts (the one exception has a CDS
length that is not a multiple of 3). BRAF's span reads ATG ... CAC TGA, and Tark gives
`NP_004324.2` and `ENSP00000288602.6` as 766 aa on both assemblies, ending `...FPVH`.
Across the 513 genes the clinical GRCh37 list covers, the file's aa maximum equals our
protein length **+1 in 510 cases**.

The 3 that differ are defects in the file or known source conflicts, not in our data:

| gene | file | ours | what it is |
|---|---|---|---|
| MEN1 `NM_130799` | 903 bp CDS, 301 aa | 1,833 bp, 610 aa | the file's genomic intervals are right and sum to 1,833 bp, but its cds/aa labels describe only 903 bp |
| CRLF2 `NM_022148.2` | 770 bp CDS, 256 aa | 792 bp, 371 aa | PAR gene; the file's CDS is not a multiple of 3. Tark: `NP_071431.2` = 371 aa |
| RYBP `NM_012234.5` | 657 bp, 219 aa | 657 bp, 228 aa | same CDS; the file agrees with the genomic annotation, Tark's `NP_036366.3` says 228 aa. The genomic/transcript conflict we already flag |

Two further internal inconsistencies found while checking, both worth passing back to
whoever maintains the file: **104 transcripts** number their CDS from 4 rather than 1
(start codon present in the interval, absent from the numbering, while the aa column still
starts at 1), and **CDY1 `NM_004680`** starts at cds 1593 / aa 531, missing its first 530
codons. HLA-B `NM_005514` has one exon whose cds range is 1 bp longer than its genomic
interval. The other 18,122 transcripts are internally consistent.

---

## A. Bugs found in source data

### A1. Cancer hotspots GRCh37 cites the wrong transcript for two genes
`AMY1A` rows cite `ENST00000330330` (Ensembl says AMY1B) and `CALM1` rows cite
`ENST00000272298` (CALM2). The GRCh38 copy of the same file cites the correct transcripts,
so the GRCh37 transcript assignment is wrong, not the gene label.

**Done:** resolved by approved symbol, which gives the correct gene.
**Impact:** none — the paralogs encode byte-identical proteins (AMY1A/B 511 aa, CALM1/2
149 aa), and none of these genes are in the universe.
**Not applied:** reporting upstream to cancerhotspots.org.

### A2. Germline intronic CSVs are malformed
`Comments` contains unquoted commas, so 106/98/10 rows (of 291/284/33) had 13–17 fields
instead of 12. Standard CSV parsing shifted every later column — the ClinVar ID column was
holding comment fragments like `" no RNA study mentioned"` instead of `3892981`.

**Done:** the fields before and after `Comments` are fixed in number, so the overflow is
folded back deterministically. A per-row validator (valid chromosome, numeric position)
passes on all 214 repaired rows.
**Not applied:** asking for a correctly quoted export.

### A3. A malformed RefSeq accession
`FGF1`'s `FORTE_h19_RefSeq` is `NM_00800` — five digits, so it cannot exist. FGF1's real
transcript is `NM_000800` (present in both assemblies at version 5).

**Done:** corrected through an explicit, visible `ID_TYPO_FIXES` entry, not silently.
**Not applied:** leaving it unresolved, which would leave FGF1 with no FORTE transcript.

### A4. Pseudoautosomal transcripts were being merged (my bug, fixed)
`NM_005088.3` (AKAP17A) is annotated twice in the RefSeq GFF — once on chrX and once on
chrY, as `rna-NM_005088.3` and `rna-NM_005088.3-2`. Keying transcript models by accession
merged the two loci, doubling exon counts and CDS length.

**Done:** models are keyed by the GFF row ID; both loci are kept.

### A5. Readthrough and antisense genes were being collapsed (my bug, fixed)
Resolving gene identity transcript-first merged `BORCS8-MEF2B`→MEF2B, `NME1-NME2`→NME2,
`DDIT4-AS1`→DDIT4, `MIR6073`→SOX6 and 37 others, because those loci share a transcript with
a component gene.

**Done:** an already-approved HGNC symbol now beats the transcript. Transcript-first still
applies when the symbol is not current, which is the case it exists for.

---

## B. Methodology decisions

### B1. The baitset file is probes, not targets — **most important open item**
`xgen-exome-hyb-panel-v2-probes-hg38.bed` is 415,115 uniform 120 bp probes spaced ~210 bp
apart. Probe footprints do not tile the captured region, so scoring exon bases strictly
under a footprint understates coverage badly: only 59 of 882 canonical picks come out fully
covered, with single-exon genes clustering at 62–71%.

**The padding is my number, not a published one.** IDT does not publish a capture-reach
figure, and no vendor document specifies 50 bp. I derived it from your own data by sweeping
the padding and taking the saturation point. Treat it as a defensible estimate, not an
authority — the only authoritative answer is the targets BED.

**Done:** padding set to **50 bp**, chosen from a sweep rather than convention. Coverage of
the 882 canonical picks against padding:

| pad | median | picks at 100% |
|---|---|---|
| 0 | 0.9506 | 59 |
| 25 | 1.0000 | 513 |
| **50** | **1.0000** | **861** |
| 75 | 1.0000 | 863 |
| 100 | 1.0000 | 863 |
| 250 | 1.0000 | 874 |

The curve saturates at 50 bp and then flattens — 100 bp buys 2 more genes, 250 bp buys 13.
50 bp is also mechanically right: 120 bp probes on a ~210 bp pitch leave designed gaps near
90 bp, which two neighbours padded 50 bp each close exactly. Going further would credit
coverage up to 250 bp into introns and hide real gaps.

Both numbers are still reported — `baitset_strict_*` (bases under a footprint, a hard lower
bound) and `baitset_padded_*`.
**Not applied:** gap-merging with a threshold — the inter-probe gap distribution is smooth,
not bimodal, so no threshold cleanly separates within-target from between-target gaps.
**What would fix it exactly:** IDT's `xgen-exome-hyb-panel-v2-targets-hg38.bed`. Drop it in
and coverage stops being modelled.

### B2. GTEx annotation version — I got this wrong twice, now corrected

**What I first said:** "GTEx does not publish a GENCODE v45 (= Ensembl 111) quantification;
the closest available is gtex_v10 on GENCODE v39 (≈ Ensembl 105)."

**What is actually true:** GTEx publishes five releases, and I had only looked at two of
them.

| dataset | GENCODE | ≈ Ensembl | build |
|---|---|---|---|
| gtex_v7 | v19 | 74 | GRCh37 |
| gtex_v8 | v26 | 88 | GRCh38 |
| gtex_v10 | v39 | 105 | GRCh38 |
| **gtex_v11** | **v47** | **113** | GRCh38 |

`gtex_v11` on GENCODE v47 is both the newest and much closer to the Ensembl 111 used
everywhere else than v39 was.

**The consequence:** querying only v10 reported newer accessions as absent from GTEx
entirely. PBRM1's `ENST00000707071.1` — the MSKCC GRCh38 canonical — is not in GENCODE v39,
so it showed as "not in GTEx". In `gtex_v11` it is **rank 2 of 21 transcripts at 1.33 TPM**.
I compounded the error by building an explanation around the wrong conclusion ("this
accession postdates GENCODE v39"), which was a true fact used to justify not looking
further.

**Fixed:** `DATASETS` is now `[gtex_v11/v47, gtex_v10/v39, gtex_v8/v26]`, newest first,
with the older releases as fallback. The script carries a note to check
`/api/v2/metadata/dataset` before concluding an accession is missing rather than unqueried.

**Also fixed while re-running:** `socket.timeout` on Python 3.9 is an alias of `OSError`,
not `TimeoutError`, so it escaped the retry handler and killed a long run outright. The
handler now catches `OSError`.

### B3. OncoKB variants are keyed by (gene, alteration, **setting**)
You asked for one row per alteration. Somatic and germline curation can disagree in
substance — CDKN2A p16INK4A `Deletion` is *Oncogenic / Loss-of-function* somatically and
*Pathogenic / Unknown* in the germline.

**Done:** setting included in the key. Affects exactly 2 alterations out of 11,787 rows.
**Not applied:** collapsing them, which would blend two different claims into one row.

### B4. Therapeutic columns are index-aligned lists
Within one variant the actionable dump contributes many (cancer type, level, drugs)
entries. Joining each column independently would break the correspondence between them, so
the lists are emitted in matching order — entry *i* of `Cancer Type` goes with entry *i* of
`Level` and `Drugs(s)`.

### B5. The FORTE inputs are reconstructed, and the reconstruction is circular
`combine_genes.R` reads `clinical_genes.txt` and `clinical_allowlist_hg19.txt` from paths
outside the repo. Both are recoverable from `_3`'s own FORTE columns (230 clinical genes,
195 hg19 allowlist rows) because only the clinical subset ever reaches the output.
`mane_v1.2_allowlist.txt` was found in `~/Downloads` and verified to be MANE v1.2 cut to
three columns (19,224/19,316 exact matches, 0 RefSeq mismatches, 92 symbol renames).

**Caveat:** reconstructing from `_3` cannot independently validate `_3`. The lineage check
does that: every column and gene of `combined_gene_panels.txt` ⊆ `_2` ⊆ `_3`, with exactly
one cell changed between `_2` and `_3`.
**Not applied:** a true from-scratch rebuild, which needs the two real FORTE assets.
OncoKB v7.0 was also unavailable; v7.7 is substituted, affecting only `Oncokb_gene` and
`Oncogene_or_TSG`.

### B6. GRCh37 is drawn on a GRCh38 axis by liftover
Validated: 3/3 landmark coordinates exact (BRAF V600E 7:140453136 → 140753336), and
1,126/1,131 GRCh37 RefSeq transcript starts lift to exactly the GRCh38 annotated start. The
4 that differ (NF1, REST, NCOA4 ×2) are genuine inter-assembly annotation changes.
Transcripts that fail to lift are marked `lift_ok: false` and shown as unplaceable rather
than drawn at wrong coordinates.

### B7. Introns are compressed by default, but intronic variants still appear
Non-coding regions are hidden by default (UTRs are kept, drawn thinner). Each intron
collapses to a fixed 14 px block with diagonal hatching so the axis is visibly not to
scale, and variants inside a compressed intron are placed proportionally within that block
rather than dropped — otherwise enabling the germline intronic track would show nothing.

### B8. Harmonised files are written to a new tree
`files/harmonized/` mirrors the source layout; raw downloads are never modified, so the
pipeline re-runs from a clean tree. **This was never explicitly confirmed** — say if you'd
rather the source files be rewritten in place.

---

## C. Interpretations of the spec you should check

### C1. "Only keep columns that have a transcript" — I kept `alternate_gene`
It carries no transcript, but it is gene identity rather than annotation, and it is how
renamed genes stay traceable. Dropped as instructed: all panel membership booleans,
`Oncokb_gene`, `Oncogene_or_TSG`, `Diff_Transcripts`, `Outside_Protein_Target`.
Oncogene/TSG still reaches the app from the merged OncoKB gene file, so nothing is lost.

### C2. Version completion happens in the app data, not in the panel file
Item 8 says keep the bare transcript when there is no subversion; "Things to notice" item 5
says complete it and mark with `*`. I read these as different layers: the panel file stays
faithful, and completion with marks happens where the app consumes it. The panel file does
carry completed versions since that is where the resolver runs — if you want it left bare
there, that is a one-line change.

### C3. The `!` mark is mine
You specified `*` for completions and no mark for GRCh37 borrowing. A third case exists —
no candidate version anywhere. The version used is the one carried by that assembly's own
RefSeq annotation release (GRCh37.p13 / Annotation Release 105, or GRCh38.p14 / Annotation
Release 110), each of which holds exactly one version per accession, so it is that
release's version rather than an arbitrary newest. It is still a guess rather than a
borrow, so it keeps the `!` mark on both assemblies, and the tooltip now names the release
and warns that a version bump can change the protein. 308 cells in the panel file
(`clinical_refseq` 212, `forte_h19_refseq` 94, `access_heme_refseq` 2).

### C4. The curated note shows on every gene page
You asked for it when MSKCC GRCh38 is one of the selected lists. It is shown whenever the
gene has one, since it is curated knowledge regardless of selection. The derived
"why this transcript won" panel is labelled *derived, not curated* when no note exists.

### C5. Four genes have an Ensembl ID in a RefSeq-named column
`CCNQ`, `IKZF1`, `RECQL4`, `RTEL1` — `combine_genes.R` copies the DMP isoform override (an
ENST) into `Clinical_RefSeq_Transcript`. Values are kept as recorded and resolved by their
real id type; consumers route on the id prefix, not the column name.

---

## D. Findings worth a human decision

### D1. MUTYH — the biggest unreasoned annotation shift (now flagged in the app)
The GRCh38 canonical pick is 521 aa against a 549 aa clinical transcript, a **−28 residue
offset** that shifts all 52 annotated OncoKB/hotspot positions. This is the classic MUTYH
nomenclature problem (p.G396D / p.G382D). **It carries no curation note**, unlike every
other pick that accepts a shift. `MYH11` (−7, 2 positions) and `HSP90AA1` (−122, 1
position) are smaller versions of the same.

Concretely, the two OncoKB variants curated on MUTYH move like this:

| clinical frame | chosen (MANE) frame | what it is |
|---|---|---|
| p.396 G | p.**368** G | G396D, the common founder variant |
| p.368 R | p.**340** R | R368Qfs*164 |

So after the switch "p.368" stops meaning R368Qfs*164 and starts meaning the founder
G396D. 77 OncoKB variants and 399 pathogenic/likely-pathogenic ClinVar variants sit on this
gene, all curated in the clinical frame.

**Done:** every gene whose OncoKB variants shift now carries a high-severity warning in the
gene page and a pill in the table, stating the counts and whether a curation note explains
it. MUTYH's reads *"There is no curation note explaining this."*

### D2. Three clinical RefSeq accessions are retired — successors all exist
`NM_000838` (GRM1), `NM_015048` (SETD1B), `NM_144993` (TET3) parse correctly and are real,
but exist in neither assembly's current RefSeq annotation. Searching every file for a
successor gives a clean answer in all three cases — and in each one it is the MANE Select
transcript that MSKCC GRCh38 has already adopted:

| gene | retired clinical | successor | already used by |
|---|---|---|---|
| GRM1 | NM_000838 | NM_001278064.2 | MANE Select, MSKCC GRCh38 |
| SETD1B | NM_015048 | NM_001353345.2 | MANE Select, MSKCC GRCh38 |
| TET3 | NM_144993 | NM_001287491.2 | MANE Select, MSKCC GRCh38 |

So no clinical transcript is actually stranded — the GRCh38 pick already points at the
replacement. Side finding: OncoKB and ACCESS Heme still reference dead accessions for these
genes (SETD1B as `XM_005253858.3`, which is itself absent from GRCh38.p14, and TET3 as
`NM_144993`).

`ENST00000376117` (LTB) is retired in Ensembl with no direct successor; `ENST00000622429`
(ARID3B), `ENST00000616182` (H2BC17) and `ENST00000605844` (TAF15) exist in GRCh38 but not
in the GRCh37 release they are recorded against.

**Successor selection is now systematic**, not hand-picked.
`scripts/find_retired_transcripts.py` scans every id referenced by any list (4,955 of them)
against the annotation of the assembly it is recorded against, and proposes a successor by
ranked rule, recording which rule fired:

1. MANE Select for the gene, **protein-identical** to the retired transcript (strongest —
   nothing curated against the old id needs renumbering)
2. MANE Select for the gene, protein differs or cannot be compared
3. the transcript MSKCC GRCh38 already uses
4. the surviving transcript most similar in protein sequence
5. the longest surviving transcript
6. none found

It separates two problems that look alike. **11 ids are withdrawn** (absent from both
assemblies) and need a replacement; **5 are merely recorded against the wrong assembly** —
alive in the other one, so the transcript is fine and only the label is wrong.

The scan found more than the three I first reported. Notably **`NM_020732` (ARID1B) is
withdrawn and referenced by four lists at once** — clinical RefSeq, lv7 DMP isoform, ACCESS
Heme and the MSKCC GRCh37 overrides. OncoKB and ACCESS Heme also carry withdrawn predicted
models: `XM_005253858` (SETD1B), `XM_011521429` (NUTM1), `XM_005252950` (NUP98),
`XM_011538481` (HDAC7).

**All of these raise a warning in the app**, carrying the successor and the rule that chose
it, plus the list of sources that still reference the dead id.

### D3. OncoKB variants: nothing is lost, 183 shift across 10 genes
`scripts/check_oncokb_preservation.py` maps every OncoKB variant from the frame OncoKB
curated it in onto the chosen GRCh38 transcript. Across 9,524 variants in 333 genes:

| outcome | variants |
|---|---|
| preserved (same codon, same residue) | 9,341 |
| renumbered | 183 |
| **lost entirely** | **0** |
| lands on a different residue | 0 |

So no OncoKB variant is dropped by any GRCh38 pick. 323 of 333 genes are completely clean.
The 10 that renumber:

| gene | shifted | of which Oncogenic / Likely Oncogenic | curator note? |
|---|---|---|---|
| **MUTYH** | **65** | **8** | **no** |
| NF1 | 39 | 9 | yes |
| FGFR1 | 39 | 0 | yes |
| CIC | 17 | 17 | yes |
| ROS1 | 15 | 10 | yes |
| **ETNK1** | **3** | **2** | **no** |
| **MECOM** | **2** | **0** | **no** |
| PBRM1 | 1 | 1 | yes |
| RAC1 | 1 | 1 | yes |
| RBM10 | 1 | 1 | yes |

Per-variant detail for all 183 is in `files/output/oncokb_preservation_variants_grch38.tsv`
(gene, protein change, position in each frame, outcome, oncogenicity, level, setting).

**An earlier version of this check was wrong and the correction matters.** It reported
FGFR1 as having 1 lost variant and 2 landing on a different residue. Both were artefacts of
trusting OncoKB's `GRCh38 Isoform` column. OncoKB names both an Ensembl and a RefSeq
transcript per gene and they do not always agree:

| gene | Ensembl named | hosts | RefSeq named | hosts | frame used |
|---|---|---|---|---|---|
| FGFR1 | ENST00000425967 (828 aa) | 4/39 | NM_001174067 (853 aa) | **39/39** | RefSeq |
| ETNK1 | ENST00000671733 (452 aa) | **3/3** | NM_018638 (363 aa) | 1/3 | Ensembl |
| NTHL1 | ENST00000219066 (312 aa) | **16/16** | NM_002528 (304 aa) | 0/16 | Ensembl |
| SRC | ENST00000358208 (553 aa) | 0/1 | NM_198291 (536 aa) | **1/1** | RefSeq |

The check now picks whichever named transcript actually hosts the protein changes, and
reports the disagreement as a finding in its own right. FGFR1's "lost" R840Q was simply
past the end of the 828 aa transcript OncoKB named — it sits comfortably on the 853 aa one
it was really curated against.

### D4. The canonical-pick rules explain everything, but order matters
Replaying them over all 889 rows explains **all 882 picks that have a transcript, with zero
unexplained**. The rules work as exception tests against a MANE Select default, not as a
seven-step ladder: 854 picks are MANE Select and every one of the 28 deviations carries a
note. Two corrections to the written order — rule 5 (ClinVar) acts as a *veto on loss* and
not a preference for "more", and within rule 7 "identical to clinical GRCh37" is far
stronger than "higher GTEx", which is a last tiebreak.

### D5. Baitset gaps on real picks
With the padded model, 8 canonical picks are below 99% coverage: `H3P6` (0%, a pseudogene
with no probes), `MGAM` (67.7%), `MRTFA` (92.2%), `PBRM1` (96.8%), `REL` (97.4%), `AR`
(97.6%), `ARID1B` (97.9%), `SMARCA2` (98.8%).

### D6. CDS/protein disagreements
1,748 GRCh38 transcripts have `cds_length != 3*(protein+1)`: 1,322 are partial CDS
(Ensembl fragment transcripts), 425 have no annotated stop codon, and **1 is a genuine
disagreement** — `NM_012234.7` (RYBP), whose GRCh38 CDS spells 219 codons against a 228 aa
record. That matches the existing curation note for RYBP. GRCh37 has 8 such cases, mostly
pseudoautosomal.
