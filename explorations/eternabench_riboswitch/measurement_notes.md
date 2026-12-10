# Understanding the EternaBench riboswitch measurements

Research notes, 29 October 2026. Exploratory documentation; no source measurements or benchmark splits have been changed.

## The experiment in plain language

These RNAs were designed to change how strongly they bind the MS2 coat protein when a small molecule is added. The small molecule is the input ligand; MS2 protein binding is the experimental output. This is an in-vitro binding experiment, not a direct measurement of gene expression.

A ligand aptamer is an RNA region that recognizes the input molecule. The MS2 aptamer is an RNA hairpin recognized by the output protein. Different folds of the whole RNA can favor or disfavor protein binding. The EternaBench paper describes measurements with fluorescent MS2 protein and small-molecule ligands at 37 degrees Celsius.

Source: [EternaBench methods, Riboswitch data](https://pmc.ncbi.nlm.nih.gov/articles/PMC9839360/#S26).

## ON and OFF describe the intended response

- An ON design should bind MS2 more strongly after adding the input ligand.
- An OFF design should bind MS2 less strongly after adding the input ligand.

These are design categories, not a pass/fail result. Both can fail experimentally. In the upstream preparation code, player puzzle names containing `Same State` map to ON, and names containing `Exclusion` map to OFF. RiboLogic designs carry an existing switch category.

Sources: [Wu et al., experimental designs](https://pubs.acs.org/doi/10.1021/acssynbio.9b00142), [pinned preparation script](https://github.com/eternagame/EternaBench/blob/3f68978c357f1158d681df59ee7a9d5b9bd2a4f2/scripts/GenerateRiboswitchDatasets.py).

## What the binding constants mean

An apparent dissociation constant, Kd, describes the protein concentration needed for binding in the experimental fit. Lower Kd means stronger binding. Kd is not the probability that a sequence is a good switch.

The raw names `KDON` and `KDOFF` refer to the intended output-on and output-off conditions, not simply to ligand being present or absent. The preparation code maps them as follows:

| Design | No input ligand | Input ligand present |
|---|---|---|
| ON | `KDOFF` | `KDON` |
| OFF | `KDON` | `KDOFF` |

`logkd_nolig` and `logkd_lig` are the natural logs after applying this mapping. The scaled versions additionally subtract ln(`min_kd_val`), a source-group reference minimum. They are not the chosen benchmark label.

Source: pinned preparation script above. All 7,228 rows agree with the mapping within 1e-7 natural-log units in our local check. The concentration unit of every inherited raw field is not yet independently verified; this does not affect the dimensionless activation ratio.

## Activation Ratio and log_AR

The source study defines activation ratio as Kd in the intended weak-binding condition divided by Kd in the intended strong-binding condition. Thus larger ratios mean greater switching in the intended direction, for both ON and OFF designs.

Source: [Andreasson et al., definition of AR](https://pmc.ncbi.nlm.nih.gov/articles/PMC9170038/).

Conceptually, AR = Kd(output-off) / Kd(output-on). The published target is `log_AR = ln(stored Activation Ratio)`.

| AR | log_AR (approximately) | Interpretation |
|---|---|---|
| 1 | 0 | Equal apparent affinities in the two conditions |
| 10 | 2.303 | Ten-fold affinity contrast in the intended direction |
| 0.1 | -2.303 | Ten-fold affinity contrast opposite to the intended direction |

Values near zero do not alone establish a successful or unsuccessful device: experimental uncertainty and application requirements matter. A large ratio also does not specify the absolute binding strength.

The source code copies the experimental ratio from `FoldChange` or `activation_ratio` and then takes its natural log. It does not recalculate that ratio from the final table's Kd columns.

## Local verification and a precision caveat

Run from the repository root in WSL:

```bash
uv run python explorations/eternabench_riboswitch/check_measurements.py
```

The detailed output is `data/inspection/eternabench_riboswitch/measurement_checks.json`.

Every published `log_AR` matches ln(stored AR). Direct Kd ratios agree at high precision in eight libraries. Small differences occur in `2_FMN`, `4_FMN`, `8_Theo`, and `8_Trp`. For example, a row in `2_FMN` stores KDON = 40.56, KDOFF = 64.88 and AR = 1.60; dividing the stored Kd values gives 1.5996055. This is consistent with rounding, but the precise history of every difference remains unverified.

Preserve the published `log_AR`; do not silently replace it with a newly calculated ratio.

## Column guide

All 30 source columns are accounted for below. Descriptions marked unresolved should not be treated as confirmed experimental definitions.

| Column(s) | Meaning or status | Initial benchmark role |
|---|---|---|
| `sequence` | Full RNA nucleotide string | Model input |
| `Activation Ratio`, `log_AR` | Experimental ratio and its natural log | Use `log_AR` as the proposed target; preserve original ratio for provenance |
| `KDON`, `KDOFF` | Apparent binding constants in intended output-on/off conditions | Measurement provenance; not input features |
| `Kd_ON`, `Kd_OFF` | RiboLogic source fields copied into the above names | Source-specific provenance; many missing values |
| `KDFMN`, `KDnoFMN` | Source-specific raw fields; exact mapping and units still unresolved | Do not use as model features |
| `logkd_nolig`, `logkd_lig` | Natural-log constants mapped to ligand-absent/present conditions | Alternative targets or provenance; not inputs to predict log_AR |
| `logkd_nolig_scaled`, `logkd_lig_scaled` | Log constants with source-group reference minimum subtracted | Alternative measurements; not inputs to predict log_AR |
| `min_kd_val` | Minimum over KDON/KDOFF in the source group in preparation code | Normalization provenance |
| `Dataset`, `Round` | Library grouping and source experimental round | Split design and analysis |
| `ligand`, `switch` | Input ligand identity and intended ON/OFF response | Experimental context; preserve for analysis |
| `Design`, `Player`, `Puzzle_Name`, `puzzle` | Source design identifiers, contributor and design-challenge provenance; identifiers need source-aware interpretation | Traceability and grouping; missingness varies |
| `NumberOfClusters` | Experimental array-cluster count used in some source quality filtering; distinct from sequence clustering | Quality/provenance; missingness varies |
| `MS2_aptamer`, `lig_aptamer`, `MS2_lig_aptamer` | Computed folding-constraint strings generated from motif rules; not directly measured full structures | Processing annotations |
| `constraints_worked` | Sequence length minus combined constraint-string length in preparation code | Processing check; not a biological measurement |
| `passed_CDHIT_filter` | Whether the upstream sequence-redundancy filter selected the row | Processing provenance; does not certify no leakage between future splits |
| `index` | Inherited source-table index, not a new benchmark identifier | Traceability only |
| `Folding_Subscore` | Sparse inherited field; exact definition unresolved | Do not use as an experimental structure label |

## Implications for our recipe

The proposed prediction is RNA sequence -> one measured `log_AR` value. Feeding the binding measurements or the original activation ratio into that predictor would reveal the answer, so these columns must remain excluded from its features. Keeping them in a table for provenance is a different decision from using them as model inputs.

Retain ligand, design category and library metadata for interpretation. A sequence-only benchmark implicitly fixes the assay conditions by its dataset definition; it does not test arbitrary ligand concentrations or environments.

Next: compare the libraries and target distributions, then justify train/validation/test grouping. Source-specific units, sparse field definitions, and precision differences remain explicit follow-ups rather than reasons to alter published labels.
