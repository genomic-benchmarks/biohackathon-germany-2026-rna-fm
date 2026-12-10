# RNA-Scope coding potential (rnascope_coding_potential)

Classify an RNA transcript as protein-coding (mRNA) or non-coding (ncRNA) from
its sequence.

## Biological question

Does a model recognise the sequence signals that mark a transcript as
protein-coding: a long open reading frame, codon usage and the three-nucleotide
periodicity of coding sequence? Does what it learns on human transfer to mouse,
zebrafish, fruit fly and yeast? The `test_sorf` split asks the harder version:
coding and non-coding transcripts whose open reading frames are short
(under 303 nt), where ORF length no longer separates the classes.

## Source

- Publication of the benchmark: Wang, Lin, Xiao, Ye, Zhang, "RNA-Scope:
  Benchmarking RNA Language Models for RNA Sequence Understanding", NeurIPS 2025
  AI for Science workshop (OpenReview lnV3NXpDiC), Section 3.3.2 and Appendix
  C.3.2. No DOI.
- Original data: CPPred (Tong and Liu, Nucleic Acids Research 47(8):e43, 2019,
  https://doi.org/10.1093/nar/gkz087). Coding transcripts are NCBI RefSeq
  transcripts with status "KNOWN"; non-coding transcripts are from the Ensembl
  release 90 ncRNA FASTA (human). The other species' sets are from Ensembl and
  RefSeq; CPPred gives no release for them.
- Data: `Coding-Potential.json` from the RNA-Scope release on Kaggle (free
  account needed), downloaded 2026-12-08.
- Processing level: L3 task-ready. The release has fixed splits.

## Input

`sequence`: the full transcript as upstream ships it, in the RNA alphabet
(A, C, G, U). 124 rows of train and test contain other letters: N in 122
test rows (118 of them zebrafish) and in one train row, and S and Y in another
train row. The 3 test_sorf rows with N are copies of test rows. Lengths range from 20 to 205,012 nt;
1,851 distinct sequences are longer than 10,000 nt.

Extra columns: `species` (upstream spelling: `human`, `Mouse`, `Zebrafish`,
`Fruit_fly`, `S.cerevisiae`, that is Homo sapiens, Mus musculus, Danio rerio,
Drosophila melanogaster and Saccharomyces cerevisiae) and `type` (upstream
class name, `mrna` or `ncrna`).

## Label

`label`: 1 = protein-coding RNA (upstream `type` `mrna`), 0 = non-coding RNA
(`ncrna`). It is the upstream `type_id`. One label per transcript, from the
database the transcript came from (RefSeq coding, Ensembl non-coding); it is an
annotation, not a measurement.

## Splits

| Split | Upstream name | Species | Rows | Share coding |
|---|---|---|---|---|
| train | `train` | human | 51,770 | 0.58 |
| val | `vali` | human | 5,753 | 0.58 |
| test | `test` | human | 16,798 | 0.51 |
| | | mouse | 51,032 | 0.61 |
| | | zebrafish | 26,256 | 0.59 |
| | | fruit fly | 21,498 | 0.81 |
| | | S. cerevisiae | 7,126 | 0.94 |
| test_sorf | `test_small` | human | 1,282 | 0.50 |
| | | mouse | 1,846 | 0.46 |
| | | zebrafish | 887 | 0.44 |
| | | fruit fly | 762 | 0.50 |
| | | S. cerevisiae | 918 | 0.55 |

- train + val is CPPred's Human-Training set (33,360 coding, 24,163
  non-coding), which CPPred drew at random from two thirds of its human data.
  RNA-Scope split it into train and val; the paper does not say how.
- test holds CPPred's five Testing sets, with the same counts. CPPred removed
  human test sequences with at least 80% identity to its training set
  (`cd-hit-est-2d -c 0.8`) and says the other species' sets were built the same
  way.
- test_sorf holds CPPred's five sORF-Testing sets: transcripts with an ORF
  under 303 nt. Every test_sorf sequence is also in test, so test_sorf is a
  subset of test and not a separate sample. The paper names only train,
  validation and test; test_sorf is kept because it is the one split in which
  sequence length does not predict the label (see Known confounders).
- Rows are kept as upstream ships them, including the duplicates listed below.

## Metric

Accuracy, as in RNA-Scope. Report it per species and next to the
majority-class baseline of that species: in test, always predicting "coding"
gives 0.94 on S. cerevisiae and 0.81 on fruit fly. Matthews correlation
coefficient (MCC), which CPPred reports, does not depend on the class balance.

## Known confounders

Each check that gb-qc flags as Fail (`evaluate-classes` on train + val + test
and on test_sorf; `evaluate-splits` of test, test_sorf and val against train).

- **Sequence lengths** (Fail, AU-ROC 0.896). Coding transcripts are much
  longer (median 2,944 vs 551 nt in train), so length alone separates the
  classes. In test_sorf the check passes (AU-ROC 0.510; median 636 vs 625 nt).
- **Data leakage, test vs train** (Fail, 2.06% of test rows). 2,524 test rows
  match a training sequence at gb-qc's default threshold, 24 sequences as exact
  copies. Most are human coding (14.6% of those rows) and zebrafish non-coding
  (5.4%). Almost all (2,495) have the same label as their training match, so
  memorisation can raise the score. This contradicts the stated 80% identity
  cutoff. The release has no gene IDs, so whether the human coding matches are
  other transcripts of the same genes is not checked.
- **Data leakage, val vs train** (Fail, 22.75% of val rows; 130 exact copies).
  Validation scores are likely to be higher than test scores because of this
  overlap; keep this in mind when reading them next to test results.
- **Sequence duplications within labels** (Fail). 4,231 rows of train + val +
  test repeat a sequence of the same label, most of them in the mouse,
  zebrafish and fruit fly test sets; 253 rows in test_sorf.
- **Duplicate sequences between labels** (Fail). 38 sequences (77 rows) are
  labelled both coding and non-coding; no model can get both copies right.
- **Unique bases** (Fail). Letters beyond A, C, G, U in 124 rows (see Input),
  kept as upstream ships them.
- **Not gb-qc checks.** The share of coding rows differs by species (see
  Splits), which inflates accuracy where one class dominates. All coding
  sequences come from RefSeq and all non-coding ones from Ensembl, so any
  formatting difference between the two databases is also a label signal.

## License

Upstream: CC BY-NC-SA 4.0, stated on the Kaggle page of the RNA-Scope release
(read 2026-12-08). The RNA-Scope paper states no licence. CPPred's article is
CC BY-NC 4.0 and states no separate licence for the data.

- This dataset: CC BY-NC-SA 4.0. Recipe only, no data committed.
