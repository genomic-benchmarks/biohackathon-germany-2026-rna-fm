# rnagym_trna_fitness

## Biological question

Predict the in vivo fitness of *Saccharomyces cerevisiae* (yeast) tRNA sequence variants from their nucleotide sequence. A model that solves this task must capture which sequence changes preserve tRNA folding, processing, and function.

## Source

- Publication: https://doi.org/10.1101/2025.06.16.660049 (RNAGym; code: https://github.com/MarksLab-DasLab/RNAGym).
- Original assays (cite when using this dataset):
  - `Domingo_2018_tRNA`: Domingo et al. (2018), *Pairwise and higher-order genetic interactions during the evolution of a tRNA* (4,175 variants).
  - `Guy_2014_tRNA`: Guy et al. (2014), *Identification of the determinants of tRNA function and susceptibility to rapid tRNA decay by high-throughput in vivo analysis* (25,491 variants).
  - `Li_2016_tRNA`: Li et al. (2016), *The fitness landscape of a tRNA gene* (65,536 variants).
- Data:
  - Assays archive: https://marks.hms.harvard.edu/rnagym/fitness_prediction/fitness_processed_assays.zip (accessed 2026-12-08; SHA-256 pinned in `source.json`).
  - Assay metadata table: https://raw.githubusercontent.com/MarksLab-DasLab/RNAGym/main/fitness/reference_sheet_final.csv (accessed 2026-12-08; SHA-256 pinned in `source.json`).
  - Mirror: https://huggingface.co/datasets/Marks-lab/RNAgym.
- Processing level: L3 task-ready.

## Input

- Sequence column: `sequence` — full-length yeast tRNA variant sequences as provided upstream (no U/T conversion, truncation, or padding).
- Alphabet: `A`, `C`, `G`, `U` (checked across all 95,202 rows; 0 missing values).
- Length range: 72 to 105 nt (`Domingo_2018_tRNA`: 72 nt; `Li_2016_tRNA`: 72 nt; `Guy_2014_tRNA`: 105 nt).
- Additional columns retained:
  - `mutant`: comma-separated substitutions relative to wild type (e.g. `G1A`, `U2C`).
  - `assay`: source assay identifier (`Domingo_2018_tRNA`, `Guy_2014_tRNA`, `Li_2016_tRNA`).
  - `wt_sequence`: wild-type construct sequence joined from `RAW_CONSTRUCT_SEQ` in `reference_sheet_final.csv` (checked: none of the three assay CSVs include an explicit wild-type row).

## Label

- Column: `DMS_score` (continuous regression target, 0 missing values).
- Measurement: deep mutational scanning fitness score in yeast (competitive growth for `Domingo_2018_tRNA` and `Li_2016_tRNA`; fluorescent reporter suppressor activity for `Guy_2014_tRNA`). Higher values indicate better growth or tRNA activity.
- Scale: raw score distributions and wild-type reference values differ across assays (`WT_DMS_SCORE` is `0` for `Domingo_2018_tRNA` and `1` for `Guy_2014_tRNA` and `Li_2016_tRNA`), so scores are not comparable across assays without per-assay evaluation.

## Splits

- Splits: `test` only (95,202 rows total across the three assays, concatenated in deterministic assay order).
- Rationale: variants within each assay differ from the same wild-type tRNA by only a few substitutions, so splitting an assay at random leaks near-identical sequences between train and test. Three assays are also too few for an internal leave-one-assay-out split.
- Evaluation protocol: score variants zero-shot using RNAGym's masked-marginal rule (mask each mutated position in turn within the variant's own sequence and sum log-likelihood ratios over mutated positions; always state the scoring rule with results), or train a probe on all other non-coding RNAGym assays while holding out one tRNA assay at a time.

## Metric

- Primary metric: Spearman rank correlation between predicted and measured `DMS_score`, computed separately per `assay` and averaged across the three assays with equal weight. Pooled correlation across assays is invalid because score scales differ.
- Baseline: number of mutations relative to `wt_sequence` (which alone reaches a Spearman correlation of approximately -0.60 on `Li_2016_tRNA`).
- Reference values: RNA-FM achieved a mean Spearman correlation of 0.46 on the tRNA assays in the RNAGym preprint and 0.33 on the later leaderboard after switching to masked-marginal scoring.

## Known confounders

- **Mutation count shortcut:** The number of mutations alone strongly anti-correlates with `DMS_score` (Spearman correlation ~ -0.60 in `Li_2016_tRNA`).
- **Assay-level length and scale differences:** `Guy_2014_tRNA` sequences are 105 nt while `Domingo_2018_tRNA` and `Li_2016_tRNA` are 72 nt, and `DMS_score` scales differ by assay. Any pooled analysis will confound sequence length/assay identity with fitness.
- **Note on `Li_2016_tRNA` library structure:** The 65,536 variants in `Li_2016_tRNA` come from read-count filtering of a random mutagenesis library across 69 sites in Li et al. (2016) (65,537 genotypes with >= 100 reads at T0, excluding wild type), rather than an exhaustive $2^{16}$ combinatorial library at 16 sites.
- **gb-qc `evaluate-classes --regression` flags (pooled across all three assays, `high` vs. `low` `DMS_score`):**
  - `Sequence lengths` (Fail, AU-ROC 0.925), `Per sequence GC content` (Fail, AU-ROC 0.950), `Per sequence nucleotide content` (Fail, AU-ROC 0.970), `Per sequence dinucleotide content` (Fail, AU-ROC 0.964), `Per position nucleotide content` (Fail, AU-ROC 0.957), and `Per position reversed nucleotide content` (Fail, AU-ROC 0.963): driven by pooling `Guy_2014_tRNA` (105 nt) with `Domingo_2018_tRNA` and `Li_2016_tRNA` (72 nt), which have distinct wild-type compositions and unaligned `DMS_score` scales. Per-assay evaluation eliminates this pooled-assay shortcut.
  - `Duplicate Sequences between Labels` (Fail): `Domingo_2018_tRNA` and `Li_2016_tRNA` mutagenize the same 72 nt wild-type tRNA construct, so overlapping variant sequences appear in both assays and can fall into opposite `high`/`low` bins due to differing assay score scales.

## License

The upstream license, where it was read, whether it permits redistribution and the evidence go in `licence` in `dataset.json`.

- Upstream data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), as stated on the Hugging Face dataset page ([Marks-lab/RNAgym](https://huggingface.co/datasets/Marks-lab/RNAgym)) and in the RNAGym preprint, which lists all three yeast tRNA assays under CC BY 4.0. The RNAGym code repository is MIT.
- This dataset: CC BY 4.0 (permits redistribution with attribution to RNAGym and the three original assay publications listed in Source).
