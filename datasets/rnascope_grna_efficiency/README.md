# rnascope_grna_efficiency

Predict the on-target cleavage efficiency of a CRISPR-Cas9 guide RNA from its
30-nt target sequence.

## Biological question

Two guides against the same gene can differ several-fold in how often Cas9 cuts,
and the sequence is most of what a designer can choose. A model that solves this
task has to know which sequences make an efficient guide: the nucleotides next to
the PAM, the base composition and secondary structure of the spacer, and which
positions tolerate which bases.

The split is built so that a model cannot answer by recognising an experiment.
Train and validation come from five studies; the six test studies are separate
publications, using different assays and mostly different cells. Doing well on the
test split means the sequence rules learned from five screens transfer to screens
the model has not seen.

What is held out is the study, not the organism: human, mouse and zebrafish all
appear on both sides of the split, and HEK293T appears as Chari_293t in training
and as Xi Xiang in test. So this measures transfer across experiments and assays,
not across species.

## Source

- Publication: https://doi.org/10.1093/nar/gkac192 (Konstantakos et al., *Nucleic
  Acids Research* 2022), the review that collected and described these screens.
  The splits are those of RNA-Scope, https://openreview.net/forum?id=lnV3NXpDiC
  (Section 3.3.3, Appendix C.3.3, Table 5).
- Data: `gRNA-Efficiency.json` from the RNA-Scope release on Kaggle,
  https://kaggle.com/datasets/b0aeeed2f6b3dfd43c1ab33b58467a466308d056b6868d861ad00e1074ce384d
  (read 2026-12-10). A free Kaggle account is needed, so the build cannot download
  it; `source.json` says where to put the file and pins its SHA-256.
- Processing level: L3 task-ready. The release ships fixed splits and one value per
  sequence.

## Input

`sequence`: the 30-nt target site of one guide, in the layout the gRNA efficiency
literature uses — 4 nt upstream, the 20-nt protospacer, the 3-nt NGG PAM, and 3 nt
downstream. Positions 26 and 27 are `GG` in 100% of rows. Every sequence in all
eleven source datasets is exactly 30 nt, in the alphabet A, C, G, U as upstream
writes it (T transcribed to U).

`dataset` carries the source dataset's name. It is not an input to the model; it
is there because the splits and the metric are defined per source dataset.

## Label

`score`: the measured on-target efficiency of that guide in that experiment, as a
single number, kept exactly as the release ships it.

**The eleven datasets are not on a common scale**, and the scores must not be
pooled across them. The assay differs: dropout and drug-resistance screens report a
log fold change and go negative (Koike-Yusa −1.49 to 6.40, Shalem −1.75 to 1.54),
Xi Xiang runs 0.04 to 95.85, which looks like a percentage rather than a fraction,
and flow-cytometry reporter assays and the rank-normalised training sets sit in 0–1.
Four of the five training datasets have a median near 0.50 with nearly every value
distinct, which is what a rank normalisation looks like; Chari_293t has a median of
0.062, so most of its guides are inefficient.

What each dataset measured, from Konstantakos et al. (2022):

| Dataset | Organism / cells | Assay, and what the value is |
|---|---|---|
| Chari_293t | human HEK293T | integrated scrambled target sites; target mutation rate |
| Doench_hg | human (which study is unsettled, see below) | pooled screen, knockout inferred from drug resistance |
| Doench_mel4 | mouse EL4 | flow cytometry on cell-surface proteins; guide abundance in target-negative cells |
| Moreno-Mateos | zebrafish | in vivo (CRISPRscan); the review does not describe the values |
| Wang-Xu_hl60 | human HL60 | dropout screen; decline in guide abundance (log fold change) |
| Gagnon | zebrafish embryos | T7 guide, RNA injection, amplicon sequencing; mutated clones |
| Koike-Yusa | mouse ESC | lentiviral dropout screen; mean log2 fold change |
| Labuhn | human HEL | fluorescent reporter knockout, flow cytometry |
| Shalem | human A375 | lentiviral screen; log2 fold change over two weeks |
| Shkumatava | zebrafish embryos | T7 guide, RNA injection, Sanger sequencing; mutated clones |
| Xi Xiang | human HEK293T | lentiviral library, amplicon sequencing; mean of day 8 and day 10 |

The review does not give the label definition for Moreno-Mateos, and names the
human Doench set only through a model name, so which Doench study `Doench_hg` comes
from is not settled here.

Shkumatava is coarse: 162 guides but only 33 distinct values, and 56% of them are
exactly 0.

## Splits

Fixed, as the release ships them, renamed `validation` → `val` to match the rest of
this repository. Splitting is by source dataset:

| Split | Source dataset | Guides | score min | median | max |
|---|---|---|---|---|---|
| train | Chari_293t | 984 | 0.000 | 0.062 | 1.000 |
| train | Doench_hg | 1,862 | 0.000 | 0.522 | 1.000 |
| train | Doench_mel4 | 781 | 0.000 | 0.493 | 1.000 |
| train | Moreno-Mateos | 835 | 0.000 | 0.492 | 1.000 |
| train | Wang-Xu_hl60 | 1,672 | 0.000 | 0.503 | 1.000 |
| **train** | **all five** | **6,134** | | | |
| val | Chari_293t | 250 | 0.000 | 0.062 | 0.440 |
| val | Doench_hg | 471 | 0.017 | 0.525 | 0.992 |
| val | Doench_mel4 | 170 | 0.004 | 0.509 | 0.995 |
| val | Moreno-Mateos | 185 | 0.000 | 0.519 | 0.997 |
| val | Wang-Xu_hl60 | 404 | 0.038 | 0.503 | 0.870 |
| **val** | **the same five** | **1,480** | | | |
| test | Gagnon | 111 | 0.000 | 0.093 | 0.950 |
| test | Koike-Yusa | 1,064 | −1.490 | 3.433 | 6.404 |
| test | Labuhn | 424 | 0.000 | 0.760 | 0.973 |
| test | Shalem | 1,278 | −1.749 | −0.008 | 1.538 |
| test | Shkumatava | 162 | 0.000 | 0.000 | 0.800 |
| test | Xi Xiang | 10,592 | 0.038 | 35.140 | 95.851 |
| **test** | **six others** | **13,631** | | | |

Train and validation divide the same five studies, so validation measures fit within
known experiments. Test holds six studies that appear nowhere in training, so it
measures transfer to an unseen experiment and assay — but not to an unseen species:
human, mouse and zebrafish each occur on both sides, and HEK293T occurs as
Chari_293t in training and as Xi Xiang in test. Xi Xiang is 78% of the test split,
so a pooled test score would mostly be that one dataset.

## Metric

Spearman correlation between predicted and measured efficiency, **computed per source
dataset** and reported per dataset, with `scoring_splits` = `test`.

Spearman only uses rank order, so it is unaffected by each dataset's scale — which is
what makes the eleven datasets comparable at all without altering their values. A
pooled Spearman over the test split would be dominated by between-dataset scale
differences rather than by guide quality, and would in effect be the Xi Xiang score.

For orientation: 45 guides appear in two different source datasets, and the
agreement between the two labs' measurements, as percentile ranks within each
dataset, is Spearman 0.465 (n = 45). Lab-to-lab reproducibility is therefore itself
limited, and a test Spearman far below 1 is expected.

## Known confounders

Checked with gb-qc 1.0.0. `evaluate-classes` was run with `--regression`, which
compares the high and low halves of the scores, **once per source dataset** — pooled,
the median would mostly separate Xi Xiang from the rest and any finding would be a
dataset label, not a property of efficient guides.

- **Near-identical guides between train and validation (`evaluate-splits`: Fail,
  17.36% of validation guides).** 358 flagged pairs over 257 of the 1,480 validation
  guides. Exactly one pair is an identical sequence, and it is also the only pair that
  crosses two source datasets (Doench_hg in validation, Chari_293t in train). The other
  357 all have the same source dataset on both sides (Doench_hg 247, Doench_mel4 108,
  Wang-Xu_hl60 2): 356 of them are 100% identical over 27 to 29 of the 30 positions —
  the same genomic window shifted by one to three bases, so two distinct protospacers
  whose 30-mers nearly coincide — and the remaining one differs by a single base over
  the full 30. They are near-twins because those studies tile guides along the same
  genes, and the train/validation division cuts through the tiling. The two measured
  scores of such a pair agree only
  moderately (Spearman 0.436), so the label is not simply copied across, but a model
  reading sequence alone sees nearly the same input twice. **Validation Spearman will
  read higher than test Spearman for this reason as well as because the test studies
  are different.**
- **Guides measured twice, between test and train (`evaluate-splits`: Warning, 0.54%
  of test guides).** 77 pairs over 74 test guides, every one with a different source
  dataset on each side (Wang-Xu_hl60↔Shalem 35, Chari_293t↔Xi Xiang 17, Doench_hg↔Xi
  Xiang 10, Wang-Xu_hl60↔Koike-Yusa 6, Wang-Xu_hl60↔Xi Xiang 4, Chari_293t↔Shalem 2,
  Doench_mel4↔Xi Xiang 2, Chari_293t↔Labuhn 1); 45 of them are exactly identical.
  The training row does not give the test label away, because each row carries its
  own lab's value on its own scale: one guide is 52.685 in Xi Xiang and 0.168 in
  Chari_293t.
- **Exact overlap is much smaller than the MMseqs2 figures.** By exact sequence:
  45 sequences shared between test and train (0.33% of test), 1 between validation and
  train (0.07%), 15 between test and validation (0.11%). Both sets of numbers are
  reported because they answer different questions — almost nothing is copied, but a
  sixth of the validation guides have a near-twin in training.
- **Base composition, weakly (`evaluate-classes`: Warning).** Per-sequence nucleotide
  and dinucleotide content separates efficient from inefficient guides a little in
  Doench_hg, Doench_mel4, Moreno-Mateos, Wang-Xu_hl60 and Xi Xiang (and per-sequence
  GC content in Moreno-Mateos), and the base at position 24 — the last base of the
  protospacer, immediately before the PAM — in Chari_293t, Doench_mel4 and Xi Xiang.
  Position 24 is the only check flagged at all in Chari_293t. The strongest signal
  over all datasets and all checks is AU-ROC 0.655 (per-sequence nucleotide content
  in Moreno-Mateos), so none of this is a shortcut that could stand in for the task.
  These are known
  sequence determinants of Cas9 activity, so they are part of the biology rather than
  an artefact, and they are left in the data.
- **GC content**, within a source dataset, has a weak and inconsistent relation to
  efficiency: Spearman 0.328 (Gagnon) and 0.283 (Moreno-Mateos) down to −0.040
  (Koike-Yusa) and −0.089 (Doench_mel4). The sign is not the same across datasets.
- **Sequence length cannot be a shortcut**: every guide is exactly 30 nt.
- **Repeated guides inside one dataset.** 5 guides occur twice in Labuhn with
  different scores (differing by 0.083 to 0.367), which is why Labuhn fails
  gb-qc's "Duplicate Sequences between Labels". They are upstream repeats and are
  kept.
- **Shkumatava cannot be checked by `evaluate-classes`**: 56% of its 162 scores are
  exactly 0, so the median is 0 and the low group comes out empty. The tool stops with
  an error on this dataset. Its scores take only 33 distinct values, so a Spearman on
  it will be heavily tied.
- **Two test datasets are too small for gb-qc to flag anything**: Gagnon (111) and
  Labuhn (424) fall below the 250-sequences-per-group floor, so most of their checks
  report Unknown rather than Pass.
- **The split is not species-disjoint, and not even cell-line-disjoint** (not a gb-qc
  check). Human, mouse and zebrafish all occur in both training and test, and HEK293T
  occurs as Chari_293t in training and as Xi Xiang in test. A score on this split is
  evidence of transfer to a new experiment, not to a new species, and any
  cell-line-specific effect shared by Chari_293t and Xi Xiang is learnable from
  training — which matters because Xi Xiang is 78% of the test split.
- **Not covered by gb-qc:** the test split is 78% Xi Xiang, so any pooled test figure
  is mostly that dataset; and the eleven assays measure different physical quantities
  (indel rate, fold change, reporter loss), which per-dataset Spearman handles but a
  pooled score does not.

## License

The upstream license, where it was read, whether it permits redistribution and
the evidence go in `licence` in `dataset.json`.

- This dataset: recipe only, no data released. The Kaggle release page states
  CC BY-NC-SA 4.0 (set by the RNA-Scope authors; read 2026-12-10), and the RNA-Scope
  paper states no license. The guides come from eleven separate published screens
  whose own terms apply to their data and which were not checked one by one, so
  redistribution is recorded as `unknown`.
