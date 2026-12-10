# rnagym_aptamer_binding

Predict in vitro RNA aptamer binding affinity (`DMS_score`) toward target proteins from RNA sequence across RNAGym aptamer binding assays.

## Biological question

RNA aptamers bind specific target proteins through sequence-encoded secondary and tertiary structure. A model solving this task must infer how sequence substitutions alter aptamer folding and protein binding affinity in vitro (`Tome_2014_GFP_aptamer` binding GFP and `Tome_2014_NELFE_aptamer` binding NELF-E) without relying on sequence-identity shortcuts.

## Source

- Publication: https://doi.org/10.1101/2025.06.16.660049 (see also https://github.com/MarksLab-DasLab/RNAGym and https://huggingface.co/datasets/Marks-lab/RNAgym)
- Data: `fitness_processed_assays.zip` from `https://marks.hms.harvard.edu/rnagym/fitness_prediction/fitness_processed_assays.zip` and `reference_sheet_final.csv` from `https://raw.githubusercontent.com/MarksLab-DasLab/RNAGym/main/fitness/reference_sheet_final.csv` (accessed 2026-12-09)
- Processing level: L3 task-ready

## Input

The `sequence` column contains full aptamer variant sequences written with the upstream alphabet (`A`, `C`, `G`, `U`), with lengths of 82 nucleotides for `Tome_2014_GFP_aptamer` (417 variants, including 236 single mutants) and 70 nucleotides for `Tome_2014_NELFE_aptamer` (2,652 variants, including 210 single mutants). Auxiliary columns `assay_id`, `mutant` (comma-separated changes relative to the wild-type construct, e.g. `U3C`), and `wt_seq` (the wild-type construct sequence from `reference_sheet_final.csv`) are included alongside `sequence` and `DMS_score`. Sequences remain model-agnostic with no `U`/`T` conversion, truncation, padding, or tokenization.

## Label

`DMS_score` is a continuous numeric in vitro binding affinity measurement per variant sequence, where higher values indicate stronger binding. `Tome_2014_GFP_aptamer` and `Tome_2014_NELFE_aptamer` use different measurement scales.

## Splits

All rows are placed in a single `test` split (`splits: ["test"]`). RNAGym defines no pre-assigned train/validation/test split, and splitting a single assay at random would leak near-identical sequences across splits. Because two assays are too few for a standalone held-out split within this dataset, evaluation should use zero-shot scoring (such as RNAGym's masked-marginal log-likelihood ratio rule summing over mutated positions in the variant sequence) or leave-one-assay-out / external non-coding probe training.

## Metric

Per-assay Spearman rank correlation between predicted and measured `DMS_score`, averaged with equal weight across assays. Pooled Spearman correlation across assays is not meaningful because `Tome_2014_GFP_aptamer` and `Tome_2014_NELFE_aptamer` use different score scales. Report a mutation-count-only baseline alongside results and state the exact scoring rule used (such as masked-marginal log-likelihood ratios), noting reference context from the RNAGym preprint/leaderboard where applicable.

## Known confounders

- **Mutation-count shortcut:** In `Tome_2014_GFP_aptamer`, variants with two mutations score higher on average than single mutants; always report the mutation-count baseline next to model results.
- **Within-assay sequence similarity, sequence length & assay scale differences:** Variants within each assay share most of their sequence, the two assays differ in sequence length (82 nt vs. 70 nt) and `DMS_score` scale, and random within-assay splits cause sequence leakage.
- **QC flags:** Any `Fail` checks reported by `gb-qc evaluate-classes --regression` on the built dataset are documented here once verified.

## License

The upstream license, where it was read, whether it permits redistribution and the evidence go in `licence` in `dataset.json`.

- This dataset: CC BY 4.0 as stated on the Hugging Face dataset card (`https://huggingface.co/datasets/Marks-lab/RNAgym`), with both `Tome_2014_GFP_aptamer` and `Tome_2014_NELFE_aptamer` listed under CC BY 4.0. Cite the original assay publications listed in `reference_sheet_final.csv`.
