# eternabench_riboswitch

Predict the published natural-log activation ratio (`log_AR`) of a designed riboswitch from its full RNA sequence.

## Biological question

Does an RNA representation help predict the change in MS2 coat-protein binding between the intended output-on and output-off conditions? The input ligand is FMN, theophylline or tryptophan. ON designs should increase MS2 binding when ligand is added; OFF designs should decrease it. These are design intentions, not experimental success labels. This is an in-vitro binding assay, not a direct measurement of gene expression. Good prediction is consistent with useful structural information but does not by itself demonstrate understanding of switching energetics.

## Source

- Publication: Wayment-Steele et al. (2022), https://doi.org/10.1038/s41592-022-01605-0.
- Original experiments: Andreasson et al. (2022), https://doi.org/10.1073/pnas.2112979119; Wu et al. (2019), https://doi.org/10.1021/acssynbio.9b00142.
- Data: [filtered riboswitch table dated 23 May 2022](https://github.com/eternagame/EternaBench/blob/3f68978c357f1158d681df59ee7a9d5b9bd2a4f2/data/EternaBench_Riboswitch_Filtered_23May2022.json.zip), pinned by commit and SHA-256 in `source.json`.
- Processing level: L3 task-ready. Use all 7,228 published filtered rows, without new exclusions. Source filtering includes canonical aptamers and sequence-redundancy reduction; it does not guarantee that future split boundaries are free of near-duplicates.
- The recipe reads the single compressed JSON table directly, with no unsafe archive extraction. `source_row` retains its original numeric JSON row key.

## Input

`sequence`: the complete synthetic RNA, 74-86 nt, uppercase A/C/G/U as published. Keep the MS2 and ligand aptamers; do not convert U/T, trim, pad, tokenize or mask the model input. Model adapters handle their own requirements.

Other columns preserve provenance: `source_row`, `Dataset`, `ligand`, `switch`, `Activation Ratio`, `KDON`, `KDOFF`, `Design`, `Player`, `Puzzle_Name`, and `puzzle`. Optional design identifiers have missing values and are not used to exclude rows. Only `sequence` is a model input. In particular, the binding constants and activation ratio must never become input features for predicting their derived label.

## Label

`label` is the published `log_AR`, unchanged: ln(stored `Activation Ratio`), dimensionless. Conceptually, activation ratio is Kd in the intended output-off condition divided by Kd in the intended output-on condition. Lower Kd means stronger protein binding. Consequently a positive label means switching in the intended direction for either design category; a negative label does not mean an OFF design.

All 7,228 labels agree with ln(stored ratio). Small differences between that ratio and a ratio recalculated from the stored Kd values occur in four libraries, consistent with limited numerical precision but not fully traced. Preserve the published label rather than silently replacing it. No missing or non-finite labels were found.

## Splits

A fixed assignment holds out whole `Dataset` libraries:

| Split | Libraries | Rows |
|---|---|---:|
| train | `Ribologic_FMN`, `Ribologic_Theo`, `Ribologic_Trp`, `1_FMN` through `5_FMN` | 4,738 |
| val | `6_FMN` | 594 |
| test | `7_FMN`, `8_Theo`, `8_Trp` | 1,896 |

This is a new benchmark split, not the original EternaFold training/test split. It tests transfer to held-out, later-numbered player libraries without splitting a library across partitions. Training includes automated RiboLogic designs and earlier player rounds. Rows are ordered by the original numeric JSON row key within each split. No random seed is required and no rows are dropped.

Split membership was chosen by source grouping and round order, not model scores. Validation contains FMN only. There are only two libraries each for theophylline and tryptophan, so they cannot occur in all three partitions while retaining whole-library separation. Test includes all three ligand types, with their original proportions. Report per-library/per-ligand results alongside pooled performance; a pooled result is dominated by FMN. Library separation alone does not establish sequence-cluster separation.

## Metric

Primary: Spearman correlation, following the shared regression probe protocol. Also report Pearson correlation and R-squared. Use the explicit validation split for model selection, then evaluate on test once. Correlation does not establish absolute calibration or performance in other assay conditions. The `gb-qc --regression` report compares median-binarized high/low labels; it is not a complete continuous-target assessment.

## Known confounders

- Library, ligand and ON/OFF design composition differ. For example, `5_FMN` has only 2 ON designs among 905 rows, whereas `7_FMN` has a higher mean label than the early FMN rounds. See the reproducible library analysis in `explorations/eternabench_riboswitch/`.
- Sequence length and GC content can reveal library/design choices even when their pooled rank correlations with the label are small (about 0.060 and 0.046 respectively). Pooled correlations do not rule out multivariate or within-library shortcuts.
- Every row shares the MS2 motif, and related ligand aptamers and design scaffolds recur. Near-duplicates may cross libraries. Whole-library separation does not remove all shared designs.
- No exact duplicate sequences occur in the published filtered table. Similarity-search results still require interpretation of alignment coverage and shared functional motifs.
- Validation is FMN-only; hyperparameter selection is not independently checked on the other ligands. Later test rounds differ from training in both experimental provenance and design history.
- Some models, notably EternaFold, were trained on subsets of RiboLogic data. Check each model's training history before claiming an independent evaluation.
- RiboLogic and player designs were assayed in related campaigns. Library-disjoint splits must not be described as independent assay batches. The target is oriented by intended ON/OFF response, so report results separately by design category as well as ligand/library.

### QC results (29 October 2026)

Run with gb-qc 1.0.0 and the official MMseqs2 binary at version `503743960fc57733a36951f5fa803cb3389af7e2`. Class QC pools all splits and compares labels above/below the median for diagnostics only. All nine main class checks are Pass (length AUROC 0.531, GC 0.527, nucleotide composition 0.523, dinucleotide composition 0.554). Sparse terminal positions can be Unknown; Pass is not a certificate of no confounding.

Split search uses the default threshold of 90 for `min(query coverage, target coverage) * percent identity`, on the full RNA sequences:

| Query split | Searched against | Flagged query rows | Flag |
|---|---|---:|---|
| test | train | 7 / 1,896 (0.37%) | Warning |
| val | train | 27 / 594 (4.55%) | Fail |
| test | val | 17 / 1,896 (0.90%) | Warning |

The validation Fail means some held-out library designs have near-identical training counterparts and can inflate model-selection scores. Test/validation similarity can also weaken evaluation independence. These alignments cover most of the sequences; a shared 19-nt motif alone cannot reach this coverage-adjusted threshold. The table is retained as a documented library-transfer benchmark, not a similarity-cleaned benchmark. No rows were removed in response to flags. A future cleaned counterpart should be a separately documented dataset, not a silent change to these splits.

The synthetic installation check correctly flagged planted GC (AUROC 0.849) and found no train-test leakage. Detailed reports, mapped hit IDs, exact commands and the local report ZIP are under `data/qc/`; regenerate them with the exploration scripts. Similarity-search negatives are heuristic, not proof of absence of homology.

## License

The pinned upstream repository carries MIT, but separate terms for the underlying experimental datasets remain unconfirmed. `licence.redistribution` is therefore `unknown`; see the evidence in `dataset.json`. No raw or generated measurements are committed.

- This dataset: recipe only pending clarification of the underlying data terms; no redistribution license is asserted for derived measurements. Recipe code and documentation follow the project's Apache-2.0 license.

## Reproduce

From the repository root:

```bash
uv run python -m shared.build eternabench_riboswitch
uv run python -m shared.check_structure
uv run python -m explorations.eternabench_riboswitch.run_qc eternabench_riboswitch
uv run python -m explorations.eternabench_riboswitch.summarize_qc
```

The QC runner requires `gb-qc` and MMseqs2; the summary command reads its completed reports. Data and QC reports stay under ignored `data/`. The exploratory scripts describe their outputs in `explorations/eternabench_riboswitch/README.md`.
