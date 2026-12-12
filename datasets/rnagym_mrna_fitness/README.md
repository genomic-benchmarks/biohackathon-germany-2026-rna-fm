# rnagym_mrna_fitness

Predict protein-coding sequence function (`DMS_score`) from nucleotide sequence across 37 RNAGym `mRNA-coding` deep mutational scanning assays.

## Biological question

Nucleotide substitutions in coding regions can alter amino acid identity, codon usage, or mRNA stability and translation efficiency, changing the measured function of the encoded protein (such as antibiotic resistance, fluorescence, binding, or stability). A model solving this task must infer which nucleotide changes preserve or disrupt protein function from the coding nucleotide sequence.

## Source

- Publication: https://doi.org/10.1101/2025.06.16.660049 (see also https://github.com/MarksLab-DasLab/RNAGym and https://huggingface.co/datasets/Marks-lab/RNAgym)
- Data: `fitness_processed_assays.zip` from `https://marks.hms.harvard.edu/rnagym/fitness_prediction/fitness_processed_assays.zip` and `reference_sheet_final.csv` from `https://raw.githubusercontent.com/MarksLab-DasLab/RNAGym/main/fitness/reference_sheet_final.csv` (accessed 2026-12-09)
- Processing level: L3 task-ready

## Input

The `sequence` column contains full nucleotide variant sequences for all 37 `mRNA-coding` assays (approximately 255,000 variants, including roughly 40,000 single mutants), written with `T` rather than `U` as published upstream. Sequence lengths span 144 to 5,592 nucleotides; sequences are stored unmodified without `T`/`U` conversion, truncation, padding, or tokenization, so downstream model adapters must explicitly define how sequences exceeding their context window are handled. Auxiliary columns `assay_id`, `mutant` (comma-separated nucleotide substitutions relative to the wild type, e.g. `G17A`), and `wt_seq` (wild-type sequence from `reference_sheet_final.csv`) are included alongside `sequence` and `DMS_score`.

## Label

`DMS_score` is a continuous numeric protein-function measurement per variant, oriented so that higher values mean better function. Because assays measure different phenotypes (e.g., antibiotic resistance, fluorescence, binding, stability), score scales vary widely across assays (for example, -87 to -1 in one assay versus 40 to 56 in another).

## Splits

All rows are placed in a single `test` split (`splits: ["test"]`). RNAGym defines no held-out split, and splitting a single assay at random would leak near-identical sequences across train and test. Evaluation should either score variants zero-shot without training (e.g., RNAGym's masked-marginal log-likelihood ratio rule summing over mutated positions in the variant sequence) or hold out one whole assay at a time and fit a probe on the remaining assays.

## Metric

Per-assay Spearman rank correlation between predicted and measured `DMS_score`, averaged with equal weight across the 37 assays. Pooled correlation across assays is not meaningful because score scales differ widely between assays. Report a mutation-count-only baseline next to results, report single mutants and multiple mutants separately for held-out assay evaluation, and state the exact scoring rule used (such as masked-marginal log-likelihood ratios; RNA-FM reached a Spearman correlation of 0.13 in the RNAGym preprint).

## Known confounders

- **Phenotype proxy & synonymous changes:** `DMS_score` measures protein function rather than direct RNA activity, and synonymous nucleotide substitutions that leave the amino acid sequence unchanged are not explicitly annotated in the upstream files.
- **Wide scale & length differences:** Assay `DMS_score` scales differ across the 37 assays, and sequence lengths span 144 to 5,592 nucleotides (exceeding the maximum input length of many RNA language models).
- **Within-assay similarity & mutation-count shortcut:** Variants within each assay share almost their entire sequence (making random within-assay splits leaky) and mutation count alone correlates with fitness; always report the mutation-count baseline.
- **`gb-qc` `Fail` checks (`high` vs. `low` across pooled assays):** `gb-qc evaluate-classes --regression` flagged 1,167 checks as `Fail` (largely driven by combining 37 distinct coding assays with different lengths, compositions, and score scales):
  - `Duplicate Sequences between Labels`
  - `Per sequence GC content`
  - `Per sequence nucleotide content` (overall and per-base `- A`, `- C`, `- G`, `- T`)
  - `Per sequence dinucleotide content` (overall and `- AA`, `- AT`, `- CC`, `- CG`, `- GC`, `- TA`, `- TT`)
  - `Per position nucleotide content` (overall, per-base `- A`, `- C`, `- G`, `- T`, and individual nucleotide/position checks across positions 1–1964)
  - `Per position reversed nucleotide content` (overall, per-base `- A`, `- C`, `- G`, `- T`, and individual reversed nucleotide/position checks across positions 47–1959)

## License

The upstream license, where it was read, whether it permits redistribution and the evidence go in `licence` in `dataset.json`.

- This dataset: CC BY 4.0 as stated on the Hugging Face dataset card (`https://huggingface.co/datasets/Marks-lab/RNAgym`); the RNAGym preprint notes assays are distributed under CC BY 4.0 or the ACS AuthorChoice agreement. Cite the original publication for each assay listed in `reference_sheet_final.csv`.
