# rnascope_ncrna_category

Assign a short non-coding RNA sequence to one of 13 categories (for example tRNA, 5S rRNA, miRNA, riboswitch, ribozyme, Y RNA).

## Biological question

A model that solves this task has to know the conserved sequence patterns of each RNA family well enough to tell the families apart, in sequences taken from many different organisms.

## Source

- Publication: https://doi.org/10.1109/TCBB.2021.3131136 (NCYPred, Lima et al., the source of the data). The task comes from the RNA-Scope benchmark (Wang et al., NeurIPS 2025 AI for Science workshop, https://openreview.net/forum?id=lnV3NXpDiC, section 3.3.3 and appendix C.3.3). The sequences come from Rfam; the NCYPred paper gives release 14.3.
- Data: `ncRNA-Category-Classification.json` from the RNA-Scope Kaggle release, https://kaggle.com/datasets/b0aeeed2f6b3dfd43c1ab33b58467a466308d056b6868d861ad00e1074ce384d, accessed 2026-12-09. It needs a free Kaggle account, so the build cannot download it; see `source.json`.
- Processing level: L3 task-ready

## Input

One RNA sequence per row, from 42 to 500 nt (median 123 nt), in the alphabet A, C, G, U. Two training rows are the exception: they are written in lowercase DNA letters (a, c, g, t). They are kept as the release gives them. The rows also have a `source_id` column with the upstream identifier of the sequence. It is not a model input.

## Label

`label` is one of 13 categories, one per sequence. The categories and their row counts in the whole file (45,447 rows) are:

| Code | Category | Rows |
|---|---|---|
| 0 | 5S rRNA | 4,996 |
| 1 | CD-box snoRNA | 4,996 |
| 2 | riboswitch | 4,995 |
| 3 | HACA-box snoRNA | 4,999 |
| 4 | tRNA | 4,996 |
| 5 | miRNA | 4,995 |
| 6 | leader | 4,995 |
| 7 | 5.8S rRNA | 448 |
| 8 | group II intron | 3,564 |
| 9 | group I intron | 1,293 |
| 10 | Y RNA | 427 |
| 11 | ribozyme | 4,626 |
| 12 | Y RNA-like | 117 |


## Splits

The release has fixed splits: 28,626 train rows (63.0%), 3,175 validation rows (7.0%) and 13,646 test rows (30.0%). Every category is spread over the splits in about the same proportions. These counts are those of Table 5 in the RNA-Scope paper and of the NCYPred paper (45,447 sequences from Rfam 14.3). The text of the RNA-Scope paper describes 31,000 sequences in total and a test set of 20%. That is the older figure in the NCYPred repository and website (31,000 sequences from Rfam 14.0).

## Metric

Accuracy, as in the RNA-Scope paper. The test set is not balanced: the largest category, tRNA, is 11.2% of the test rows, so the majority-class baseline is 11.2%. Large categories count for more in the score than the small ones: three categories have fewer than 500 rows in total.

## Known confounders

gb-qc compared every pair of the 13 categories (78 pairs). The 12 pairs that include Y RNA-like have no flags for most checks, because that category has too few sequences to compare, so the counts below are out of 78.

- Unique bases (gb-qc class reports: Fail for 22 of 78 pairs). The failing pairs are exactly those that compare HACA-box snoRNA or tRNA with another category (11 pairs each; HACA-box against tRNA passes). One HACA-box row and one tRNA row, both in the training set, are written in lowercase DNA letters (a, c, g, t), and every other row uses uppercase A, C, G, U. A sequence with these characters could be assigned to its category without reading the sequence, but only these two rows have them.

- Sequence lengths (gb-qc class reports: Fail for 49 of 78 pairs). Sequence length alone separates these pairs, with AU-ROC from 0.71 to 1.00 (median 0.88), and 21 pairs reach 0.90 or more. Group I intron against tRNA, 5S rRNA, Y RNA and 5.8S rRNA reaches 1.00. The median length by category runs from 74 nt for tRNA to 344 nt for ribozyme (miRNA 105, 5S rRNA 119, group II intron 134, leader 224, group I intron 275). Part of this is the biology of the families, but a model can score above chance on many pairs from length alone.

- Per-sequence GC content (gb-qc class reports: Fail for 29 of 78 pairs). GC content alone separates these pairs, with AU-ROC from 0.70 to 0.85 (median 0.75). The highest are CD-box snoRNA against tRNA (0.85) and against ribozyme (0.84).

- Per-sequence nucleotide content (gb-qc class reports: Fail for 52 of 78 pairs). The share of single nucleotides separates these pairs, with AU-ROC from 0.70 to 0.95 (median 0.82).

- Per-sequence dinucleotide content (gb-qc class reports: Fail for 62 of 78 pairs). The share of two-nucleotide combinations separates these pairs, with AU-ROC from 0.71 to 0.94 (median 0.83).

- Per-position nucleotide content (gb-qc class reports: Fail for 55 of 78 pairs). The nucleotide frequency at at least one position, counted from the 5' end, separates these pairs, with AU-ROC from 0.71 to 0.93 (median 0.81). Sequences differ in length, so a late position is compared only among the sequences that reach it.

- Per-position reversed nucleotide content (gb-qc class reports: Fail for 59 of 78 pairs). The same check counted from the 3' end, with AU-ROC from 0.72 to 0.93 (median 0.83).

Across these six checks, 15 pairs of categories fail all six. The composition and length of a sequence together carry much of the category, so a model can score well here without learning the conserved patterns of the families.

## License

The upstream license, where it was read, whether it permits redistribution and
the evidence go in `licence` in `dataset.json`.

- This dataset: CC BY-NC-SA 4.0, as stated on the RNA-Scope Kaggle release. The sequences come from Rfam (CC0) via NCYPred, whose GitHub repository is GPL-3.0 and states no terms for its dataset. Recipe only, no data released.