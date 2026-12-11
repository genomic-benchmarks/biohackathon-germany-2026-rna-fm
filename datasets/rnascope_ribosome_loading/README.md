# rnascope_ribosome_loading

Predict the mean ribosome load (MRL) of a 50-nt 5' UTR from its sequence, as measured by polysome profiling in HepG2 cells.

## Biological question

Mean ribosome load measures how many ribosomes an mRNA carries. A model that solves this task has to know how the 5' UTR sequence affects the start of translation.

## Source

- Publication: https://doi.org/10.1038/s41467-024-49508-2 (Castillo-Hair et al., Nat Commun 15:5284, 2024, the source of the measurements). The task comes from the RNA-Scope benchmark (Wang et al., NeurIPS 2025 AI for Science workshop, https://openreview.net/forum?id=lnV3NXpDiC, section 3.3.2 and appendix C.3.2; split sizes in Table 5).
- Data: `Ribosome-Loading.json` from the RNA-Scope Kaggle release, https://kaggle.com/datasets/b0aeeed2f6b3dfd43c1ab33b58467a466308d056b6868d861ad00e1074ce384d, accessed 2026-12-10. It needs a free Kaggle account, so the build cannot download it; see `source.json`. The original measurements are deposited in GEO as GSE232927.
- Processing level: L3 task-ready

## Input

One 5' UTR sequence per row. All 789,594 sequences are 50 nt long and use the alphabet A, C, G, U. There are no duplicate sequences, and no sequence appears in more than one split. Sequences are kept as the release gives them. The rows also have a `reads` column, the sequencing read count of the sequence. The release used it to build the splits. It is not a model input.

## Label

`label` is the mean ribosome load of the sequence, one continuous value per row, measured in HepG2 cells. The RNA-Scope paper does not state a unit, so the label is taken as shipped. Values run from 0.00 to 8.50.

## Splits

The release has fixed splits: 759,594 train, 10,000 validation and 20,000 test rows. They are built from the read counts, not from sequence similarity. The sequences are ranked by reads, the top 20,000 form the test set, the next 10,000 the validation set and all others the training set. By our own count:

| Split | Rows | Reads (min / median / max) | Label mean | Label SD | Label range |
|---|---|---|---|---|---|
| train | 759,594 | 2 / 25 / 740 | 3.60 | 1.78 | 0.00 to 8.50 |
| val | 10,000 | 740 / 795 / 863 | 3.93 | 1.05 | 0.79 to 6.55 |
| test | 20,000 | 863 / 1,084 / 26,752 | 3.93 | 1.01 | 0.75 to 6.48 |

## Metric

R-squared on the test set, as in the RNA-Scope paper. By my own count, predicting the training mean for every test sequence gives an R-squared of about -0.11, because the test labels have a higher mean and a narrower spread than the training labels.

## Known confounders

- Data Leakage (gb-qc split report: Fail). 63.17% of the test sequences (12,633 of 20,000) have a high-similarity hit in the training set, where the flag is Fail at 2% or more. In the other direction, 2.70% of the training sequences (20,506 of 759,594) are hit by a test sequence. gb-qc lists 20,603 high-similarity alignments, and the best hits shown in the report cover the whole sequence at 98% identity or more. Because the split follows read depth and not sequence similarity, most test sequences have a near-identical sequence in the training set. A model can therefore score well on the test set partly by recognising training sequences, and the R-squared it earns there is not evidence that it generalises to new 5' UTRs.

## License

The upstream license, where it was read, whether it permits redistribution and
the evidence go in `licence` in `dataset.json`.

- This dataset: CC BY-NC-SA 4.0, as stated on the RNA-Scope Kaggle release. The RNA-Scope paper states none. The paper by Castillo-Hair et al. is CC BY 4.0, and no licence was found for the GEO data (GSE232927); the Zenodo record linked from the article holds the authors' code only. Recipe only, no data released.