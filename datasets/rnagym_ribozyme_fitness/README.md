# rnagym_ribozyme_fitness

Predict ribozyme variant functional activity (`DMS_score`) from its RNA sequence across RNAGym ribozyme deep mutational scanning assays.

## Biological question

Ribozymes are catalytic RNA molecules—most often self-cleaving ribozymes—whose enzymatic activity depends on folding into a functional structure and maintaining catalytic geometry. A model solving this task must capture how single and multi-nucleotide sequence changes affect RNA folding stability, secondary/tertiary structure, and catalytic activity without relying on sequence-identity shortcuts.

## Source

- Publication: https://doi.org/10.1101/2025.06.16.660049 (17 June 2025; see also https://github.com/MarksLab-DasLab/RNAGym and https://huggingface.co/datasets/Marks-lab/RNAgym)
- Data: `fitness_processed_assays.zip` from `https://marks.hms.harvard.edu/rnagym/fitness_prediction/fitness_processed_assays.zip` and `reference_sheet_final.csv` from `https://raw.githubusercontent.com/MarksLab-DasLab/RNAGym/main/fitness/reference_sheet_final.csv` (accessed 2026-12-08)
- Processing level: L3 task-ready

## Input

The `sequence` column contains the full variant RNA sequence using the upstream alphabet (`A`, `C`, `G`, `U`), with sequence lengths spanning 45 to 425 nucleotides. Auxiliary columns `assay_id`, `mutant` (comma-separated changes relative to the reference construct, e.g. `G17A`), and `wt_seq` (the reference construct sequence from `reference_sheet_final.csv`) are included alongside `sequence` and `DMS_score`. Sequences are kept model-agnostic without `U`/`T` conversion, truncation, padding, or tokenization.

## Label

`DMS_score` is a continuous numeric deep mutational scanning (DMS) fitness/activity measurement per variant sequence (higher values indicate higher measured activity; assay-specific scales/units follow each upstream experiment).

## Splits

All retained rows are placed in a single `test` split (`splits: ["test"]`). RNAGym defines no pre-assigned train/validation/test split, and splitting variants of a single ribozyme assay at random would leak near-identical sequences across splits. Zero-shot scoring (such as RNAGym's masked-marginal log-likelihood ratio rule summing over mutated positions in the variant sequence) or leave-one-assay-out evaluation should be used rather than random within-assay splitting.

## Metric

Per-assay Spearman rank correlation between predicted and measured `DMS_score`, averaged with equal weight across assays (pooled Spearman correlation across assays with different score scales is not meaningful). Following the dataset specification, report a mutation-count-only baseline alongside model results, state the exact zero-shot scoring rule used (such as masked-marginal log-likelihood ratios), and note reference context from the RNAGym preprint/leaderboard where applicable.

## Known confounders

- **Mutation count / shortcut signal:** Many variants introduce mutations at a small set of positions, so mutation count alone correlates with activity in several assays; always report the mutation-count baseline next to results.
- **Within-assay sequence similarity & length differences:** Variants within an assay share most of their sequence, and assays vary in sequence length (45–425 nt) and experimental score scale/distribution; random within-assay splits cause leakage, and pooling raw scores across assays is confounded by scale differences.
- **Excluded duplicate and restricted-license assays:** `Roberts_2023_cepeb3_ribozyme` is omitted because its 21,321 sequences duplicate `Beck_2022_ribozyme`, and `Kobori_2018_ribozyme` is omitted due to ACS AuthorChoice terms rather than CC BY 4.0.
- **QC `Fail` checks (`gb-qc evaluate-classes --regression`, high vs. low `DMS_score`):**
  - `Per position nucleotide content` (`Fail`, including aggregate per-base summaries for `A`, `C`, `G`, `U` and specific nucleotide-position checks such as `A` at positions 26, 29, 56, 84, 92, 94, 108, 117, 119, 120, 129, 140; `C` at positions 8, 17, 71, 72, 81, 84, 101, 113, 114, 128, 129, 132; `G` at positions 53, 59, 73, 89, 93, 106, 113, 117, 124, 128, 137, 140; and `U` at positions 49, 72, 76, 87, 90, 100, 102, 108, 111, 132, 135). Because assays have different lengths, constructs, and score scales, pooling across assays into high/low `DMS_score` groups creates positional composition differences across sequence coordinates.
  - `Per position reversed nucleotide content` (`Fail`, including aggregate per-base summaries for `A`, `C`, `G`, `U` and specific reverse-coordinate position checks such as `A` at positions 31, 33, 62, 77, 90, 93, 105, 112, 113, 117, 120, 123, 131, 134; `C` at positions 50, 57, 60, 66, 70, 102, 109, 121, 131, 139; `G` at positions 1, 66, 79, 84, 85, 87, 93, 112, 113, 119, 120, 126, 140; and `U` at positions 39, 49, 76, 102, 132, 140), reflecting construct-specific sequence structure and variable sequence lengths when aligned from the 3' end.

## License

The upstream license, where it was read, whether it permits redistribution and the evidence go in `licence` in `dataset.json`.

- This dataset: CC BY 4.0 as stated on the Hugging Face dataset card (`https://huggingface.co/datasets/Marks-lab/RNAgym`), excluding `Kobori_2018_ribozyme` (noted under ACS AuthorChoice in the dataset issue) and `Roberts_2023_cepeb3_ribozyme` (duplicate of `Beck_2022_ribozyme`). Original assay publications should also be cited per `reference_sheet_final.csv`.
