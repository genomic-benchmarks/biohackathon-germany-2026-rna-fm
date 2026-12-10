# RNA-Scope splicing event (rnascope_splicing_event)

Classify the alternative splicing event type that an RNA sequence represents.

## Biological question
Do RNA language models capture the sequence signals that define alternative
splice site use, exon skipping and intron retention, and does this transfer
from human to Arabidopsis and rice?

## Source
- Publication: Wang, Lin, Xiao, Ye, Zhang, "RNA-Scope: Benchmarking RNA
  Language Models for RNA Sequence Understanding", NeurIPS 2025 AI for Science
  workshop (OpenReview lnV3NXpDiC), Section 3.3.1 and Appendix C.3.1. No DOI.
- Original data: DeepASmRNA (Cao et al., iScience 25(11), 2022); events called
  with SUPPA.
- Data: RNA-Scope release on Kaggle (free account needed).

## Input
RNA sequence (U alphabet) that is the concatenation of sequence1, sequence2
and sequence3: two flanking segments of up to 100 nt and an event-specific
middle segment. It is not a full transcript.

## Label
One of four event types per row: A3 (0), SE (1), RI (2), A5 (3).
The paper calls the task multi-label; the release has one label per row.

## Splits
Train 52,008 and validation 17,313 (human). Test 32,052: human 14,383,
Arabidopsis 11,237, rice 6,432, filtered to under 80% identity to train
(CD-HIT, per the paper).

## Metric
Macro F1.

## Known confounders
- Sequence lengths (gb-qc class reports: Fail for A3 vs SE, A3 vs RI and
  RI vs A5). Sequence length alone separates the event types: AU-ROC 0.73
  (A3 vs SE), 0.82 (A3 vs RI) and 0.73 (RI vs A5). Median length by class is
  A3 235, A5 277, SE 311 and RI 385 nt. The event-specific middle segment,
  whose length depends on the event type, accounts for most of this
  difference, so a model can score above chance from sequence length alone.

- Per-position nucleotide content (gb-qc class reports: Fail for A3 vs RI,
  A3 vs A5, SE vs RI and SE vs A5). The flagged positions are fixed: 101-102
  counted from the 5' end (U at 102 in the RI comparisons; G at 101 and U at
  102 in the A5 comparisons). In sequences with a 100-nt 5' flank these are
  the first two nucleotides of the event segment. Nucleotide composition at
  these positions differs strongly between classes, so part of the class
  signal sits at fixed positions.

- Per-position reversed nucleotide content (gb-qc class reports: Fail for
  A3 vs A5 and RI vs A5). The flagged position is 102 counted from the 3'
  end (A). In sequences with a 100-nt 3' flank this is the second-to-last
  nucleotide of the event segment. Nucleotide composition at this position
  differs strongly between classes, so part of the class signal sits at a
  fixed position.

- Duplicate sequences between labels (gb-qc class report: Fail for A3 vs A5).
  One sequence appears under both labels: identical input with opposite
  labels, so no model can get both right. This affects a single sequence.

- Data leakage (gb-qc split report: Fail). 1,331 of 32,052 test sequences
  (4.15%) have a high-similarity match in train (1,593 alignments). The first
  100 listed alignments are exact, full-length duplicates of training
  sequences. All are human test rows, and each has the same label as its
  training copy. This contradicts the paper's statement that test sequences
  are below 80% identity to train. Test scores on the affected sequences
  partly reflect memorisation, so the human test score is likely inflated.

## License
Upstream: CC BY-NC-SA 4.0 (Kaggle page). The paper states no licence; the
GitHub repo (CMB-BNU/DeepASmRNA) has none, its download page states none (checked 2026-12-08). The RNA-Scope paper states none.
This dataset: CC BY-NC-SA 4.0.