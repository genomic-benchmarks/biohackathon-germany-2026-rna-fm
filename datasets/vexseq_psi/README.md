# vexseq_psi

Predict the percent spliced in (PSI, 0–100) of an alternative exon construct in
HepG2 cells from its sequence: 161–166 nt of human genomic sequence holding an
exon of 68–97 nt with its flanking intron, as assayed in the Vex-seq splicing
reporter. The single-sequence framing of the Vex-seq data; the variant-pair
framing (ΔPSI from ref and alt) stays in
[`_candidates/vex_seq.md`](../_candidates/vex_seq.md).

## Biological question

How strongly is an alternative exon recognised by the spliceosome, given only
its sequence? To predict PSI a model has to read splice-site strength (the
5'SS and 3'SS, the polypyrimidine tract and branch point in the ~50 nt of
flanking intron), exonic and intronic splicing enhancers and silencers, and how
a single nucleotide change or small indel shifts that balance. The constructs
come in families: for each exon there is the reference, up to 45
variants that differ from it by one ExAC variant, and controls with consensus
or mutated splice sites. The score difference between a variant and its exon's
reference is the predicted change in inclusion, comparable to the measured
ΔPSI (see Metric).

## Source

- Publication: Adamson, Zhan & Graveley 2018, Genome Biology 19:71,
  https://doi.org/10.1186/s13059-018-1437-x
- Data: the authors' repository https://github.com/scottiadamson/Vex-seq,
  pinned to commit `36d9c4a6` (head of `master`, last pushed 2019-04-22):
  `preprocess_data/68_97_final_sequences_fixed.tsv` (the library, one row per
  barcode; also Table S1 of the article) and
  `processed_files/read_counts_PSI_values.tsv` (per-replicate read counts and
  PSI with their means). The same per-replicate values are in GEO GSE113163
  (GSM3098249–GSM3098254, public 2018-04-17), which the recipe doesn't need.
  The CAGI5 copies of the data are not used (License).
- Processing level: L3 task-ready. The recipe joins the two tables, collapses
  the barcodes of a construct and applies the chromosome split.

## Input

`sequence`: the `Sequence` column of the library table, the genomic part of a
construct: at least 50 nt of upstream intron, an alternative exon of 68–97 nt
and at least 20 nt of downstream intron, from GRCh37/hg19. It is 161–166 nt
long (165 or 166 for 97% of the constructs) and in DNA letters, A/C/G/T only,
with the variant applied for the variant constructs. `Final Sequence`, which
adds the constant reporter flanks and the construct's barcode (225–230 nt), is
not used: each variant has three barcodes and each control four, which would
make three or four near-identical rows of one construct. The barcodes of a
construct share one `Sequence`, so the 7,490 barcode rows collapse to 2,389
constructs, 2,385 of which have read counts.

One row per construct, 2,385 rows in all: 2,062 variants, 110 references
(`Control_Original`, the exon as in the genome), 109 with consensus splice
sites (`Control_Consensus`) and 104 with mutated splice sites
(`Control_Mutated`). Columns besides `sequence` and `label`:

| Column | What it holds |
|---|---|
| `psi_k562` | The same construct's mean PSI in K562 cells: a second label, for a cross-cell-line check |
| `reads_hepg2`, `reads_k562` | Inclusion plus exclusion reads over the three replicates of the cell line: the depth behind the PSI |
| `construct` | The upstream ID: chromosome, hg19 position, ref and alt joined by underscores, as in `chr10_114724268_T_C`; for the controls `chr10_114724268_Control_Original`, `_Control_Consensus` or `_Control_Mutated` |
| `construct_type` | `variant`, `reference`, `consensus` or `mutated` |
| `exon` | The exon's hg19 coordinates, `chr:start-end`: the grouping key. All constructs of an exon are in one split |
| `chromosome`, `strand` | Of the exon |

## Label

`label`: PSI in HepG2 cells, 0–100, in percentage points. For each biological
replicate, PSI = 100 × inclusion reads / (inclusion + exclusion reads) from
amplicon sequencing of the reporter's spliced RNA, with UMI-collapsed reads;
reads of other, unannotated isoforms are not counted. The label is the mean of
the three replicates (`mean_PSI_H` upstream; the K562 label is `mean_PSI_K`).
Upstream dropped barcodes whose plasmid reads carried the wrong sequence;
4 of the 2,389 library constructs have no counts upstream and are not in the
dataset. Median PSI by construct type:
reference 69.8, variant 72.1, consensus splice sites 88.3, mutated splice
sites 0.0 (49 of the 104 are exactly 0). HepG2 and K562 PSI agree at Pearson
r = 0.96. Depth: the median construct has 587 HepG2 reads, the 5th percentile
136, the minimum 28.

## Splits

The CAGI5 Vex-seq challenge split, by chromosome, with a validation chromosome
taken out of train:

| Split | Chromosomes | Constructs | Exons |
|---|---|---|---|
| train | chr1–5, chr7, chr8 | 953 | 44 |
| val | chr6 | 160 | 9 |
| test | chr9–22, chrX | 1,272 | 60 |

The split is by exon, never by variant: all constructs of an exon (reference,
variants, controls) share about 160 nt and the exon's baseline inclusion, and
the median exon has 21 constructs, so a random split would hand a model the
exon's PSI. The test chromosomes are the CAGI5 ones, so results compare with the
CAGI5 and MMSplice results on this data (CAGI5 had 1,098 test variants on
these chromosomes, against 1,104 here, and 957 training variants against 958
in train and val together). chr6 was chosen as the validation chromosome on
counts alone, before any model was run: among the training chromosomes it is
the one whose constructs come closest to a seventh of the training set while
holding more than a handful of exons (9 exons; chr2 would take 210
constructs, chr1 361). Three exons (two in test, one in train; 7 variants in
all) have no reference construct upstream; they are kept, grouped by their
exon coordinates like the others.

## Metric

Spearman correlation between predicted and measured PSI on the held-out exons,
with Pearson alongside, as the issue asks. PSI is bounded and the controls sit
at its ends, so a rank metric is the robust one. Report the correlation for
all constructs and for the variants alone; the controls are a check with a
known answer: the mutated-splice-site constructs must score low, and the
consensus ones higher than their exon's reference. For variant effects,
subtract the exon's reference score from the variant's: that difference is a
predicted ΔPSI, comparable to the measured one in the variant-pair framing.

## Known confounders

- **Exon identity.** The PSI of a variant correlates with its exon's reference
  PSI at Spearman 0.89, and with the mean PSI of its sibling variants
  (leave-one-out) at 0.90: the between-exon SD of variant PSI is 29.7
  points, the within-exon SD 10.7. Most variants barely move inclusion (the
  median |variant − reference| is 3.9 points, 60% are within 5). So a model
  scores well on this dataset by telling strongly from weakly included exons
  apart, and a variant-level score (Metric) is what shows whether it reads
  variant effects too. The exon-disjoint split keeps a model from memorising
  the exon, but any feature that marks the exon still works within a split.
- **GC content and composition.** GC content correlates with PSI at Spearman
  −0.22 (−0.28 among the variants); the gb-qc report flags per-sequence GC,
  nucleotide and dinucleotide content as Warning (AU-ROC 0.64–0.66 for high
  versus low PSI), none as Fail. Length is nearly constant (165 or 166 nt for
  97% of constructs, shorter only in indel variants) and correlates with PSI
  at Spearman −0.15.
- **Splice-site controls.** The consensus and mutated constructs carry
  textbook splice sites and the extreme labels (PSI 88 versus 0): any model
  with a splice-site motif scores them, and they inflate a correlation over
  all constructs. Report the variants alone as well (Metric).
- **Read depth.** PSI from few reads is noisier; depth correlates weakly with
  PSI (Spearman 0.10). `reads_hepg2` and `reads_k562` are in the table for a
  depth-stratified check.
- **Library design.** The exons are 68–97 nt long, the variants are ExAC
  population variants (not disease-enriched), 91 of them indels, and the
  reporter context is a fixed globin minigene, so there is no genomic context
  beyond the 161–166 nt and no cell-type-specific context. HepG2 and K562
  agree at r = 0.96, so `psi_k562` is a replication rather than an
  independent task.
- **Near-duplicates within a split.** Every variant differs from its reference
  by one variant, so each split is a set of 160-nt near-duplicate families.
  Between splits there is no overlap: the gb-qc leakage check on the splits
  finds no test or validation sequence in train, so at gb-qc's default
  thresholds no exon has a paralogue across the splits (the card's open
  question).

## License

The upstream license, where it was read, whether it permits redistribution and
the evidence go in `licence` in `dataset.json`.

- This dataset: CC BY 4.0. The article is CC BY 4.0 and its publisher's note
  puts the data made available in it under the CC0 1.0 waiver; the recipe
  reads that data from the authors' repository, whose README states MIT for
  the software. The CAGI5 copies of the data are not used, so the CAGI data
  use agreement doesn't apply.
