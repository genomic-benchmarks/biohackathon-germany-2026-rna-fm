# rnagym_splicing_fitness

Predict how substitutions in a human exon change how well the exon is spliced,
from the variant's exon sequence, in the two splicing assays of RNAGym's
fitness benchmark.

## Biological question

Whether an exon is spliced into the mRNA depends on short signals inside it:
enhancers and silencers that splicing factors bind, and RNA structure. Both
assays mutate one exon of a minigene in human HEK293 cells and measure, for
each variant, how much of it ends up in spliced mRNA. A model that solves the
task must know which substitutions create or destroy such signals. It gets
only the exon, 63 or 51 nt: no intron, no splice site and no reporter context.

## Source

- Publication: https://doi.org/10.1101/2025.06.16.660049 (RNAGym; code:
  https://github.com/MarksLab-DasLab/RNAGym)
- The assays, to cite with any use of this dataset:
  - `Julien_2016_mRNA`: Julien et al. 2016, "The complete local
    genotype-phenotype landscape for the alternative splicing of a human
    exon", Nature Communications 7:11558,
    https://doi.org/10.1038/ncomms11558. FAS/CD95 exon 6.
  - `Ke_2017_mRNA`: Ke et al. 2018, "Saturation mutagenesis reveals manifold
    determinants of exon definition", Genome Research 28:11–24 (online
    December 2017), https://doi.org/10.1101/gr.219683.116. A 51-nt internal
    exon in a three-exon minigene.
- Data:
  - https://marks.hms.harvard.edu/rnagym/fitness_prediction/fitness_processed_assays.zip
    (22 MB, file dates 2025-11-16, read on 2026-12-08). The URL has no
    version: `source.json` pins the file by its SHA-256. It is the same file
    as in `rnagym_trna_fitness`. The recipe reads
    `assays/Julien_2016_mRNA.csv` and `assays/Ke_2017_mRNA.csv`.
  - The assay table `fitness/reference_sheet_final.csv` of the code
    repository, pinned to commit `2238970b`, for the wild-type sequences.
  - The same data is on Hugging Face:
    https://huggingface.co/datasets/Marks-lab/RNAgym
- Processing level: L3 task-ready

## Input

`sequence` is the variant's whole exon, as upstream writes it, with U: 63 nt in
`Julien_2016_mRNA` and 51 nt in `Ke_2017_mRNA`. The alphabet is A, C, G, U,
and no value is missing. There are 5,748 rows, 189 and 5,559.

Other columns:

- `assay`: `Julien_2016_mRNA` or `Ke_2017_mRNA`. Scores are computed per
  assay.
- `mutant`: the substitutions against the wild type, for example `G2A,U3C`.
- `n_mutations`: how many substitutions `mutant` lists.
- `wt_sequence`: the assay's wild type, from `RAW_CONSTRUCT_SEQ` in the assay
  table. Neither assay file has a row for the wild type.

The recipe checks every row: the wild type with the substitutions of `mutant`
applied is the `sequence`, in all 5,748.

What the rows hold:

- `Julien_2016_mRNA` is the complete single-substitution scan: 63 positions
  times 3 bases.
- `Ke_2017_mRNA` has 142 single substitutions (positions 2 to 48, three per
  position, with one listed twice), 430 double substitutions, of which 419
  are tandem, and 4,987 rows with three to seven substitutions. The article's
  abstract describes single and tandem dinucleotide substitutions in 5,560
  minigenes. Against RNAGym's wild type, most rows carry more than that.
  Position 10 explains much of the difference: it is U in the wild type, but
  C in 2,182 rows, A in 1,126 and G in 70. So most rows look like one or two
  substitutions on top of a changed position 10, which RNAGym's `mutant`
  counts along with them.
- 26 sequences of `Ke_2017_mRNA` are listed twice. Each pair is the same
  row twice: the same `mutant` and the same score, not two mutation labels as
  issue #75 expected. They are kept, as the issue asks, so that the rows are
  RNAGym's and a score is comparable with its leaderboard. There are 5,533
  distinct sequences. Dropping the repeats changes none of the correlations
  below by more than 0.002.

## Label

`DMS_score`: the splicing efficiency that RNAGym gives for the variant, one
value per row. Higher means better splicing. The two assays use different
scales:

- `Julien_2016_mRNA`: the article's enrichment score, the variant's frequency
  in the spliced mRNA over its frequency in the plasmid library, relative to
  the wild type and in log2. The wild type is 0. The scores run from −6.7 to
  1.5, with a median of −0.14, and 62% are below 0.
- `Ke_2017_mRNA`: positive values from 0.0004 to 6.5, with a median of 0.43.
  The assay table gives the wild type as 0.187, and 40% of the rows are below
  it.

## Splits

One split, `test`, with every row: `Julien_2016_mRNA` first, then
`Ke_2017_mRNA`, each in upstream's order.

There is no train split, because no split within an assay is clean: its
variants share all but one to seven nucleotides, so a random split puts near
copies of every test sequence in train. RNAGym itself scores models without
training. Two ways to score, as issue #75 sets out:

- Without training, with the masked-marginal rule of RNAGym's leaderboard:
  mask each mutated position in turn inside the variant's own sequence, and
  sum the log-likelihood ratios over the mutated positions. RNAGym's scores
  changed when it switched to this rule, so state the rule with every result.
- With a probe: fit it on all other non-coding RNAGym assays, such as
  `rnagym_trna_fitness`, and score a held-out assay of this dataset. Two
  assays are too few to hold one out within the dataset.

`diagnostics.residual` needs a train split, so it doesn't run on this dataset
alone.

## Metric

Spearman correlation between predicted and measured `DMS_score`, computed per
assay and then averaged over the two assays with equal weight. Never pool the
rows: the scales differ, and the assay alone then correlates with the score
(Spearman 0.21).

Reference values, from issue #75: in the RNAGym paper, RNA-FM reached 0.10 on
the two assays and RiNALMo 0.35.

Floors that use no model, on these rows, with 95% bootstrap intervals:

| Predictor | `Julien_2016_mRNA` | `Ke_2017_mRNA` | Mean |
|---|---|---|---|
| Number of mutations (the issue's baseline) | undefined: all are single | −0.01 [−0.04, 0.01] | undefined |
| GC content of the variant | 0.45 [0.33, 0.57] | 0.49 [0.47, 0.51] | 0.47 |
| C at position 10 | not applicable | 0.73 [0.72, 0.74] | |

So GC content alone scores above both reference values, and in
`Ke_2017_mRNA` one position scores far above them. The sign of the GC floor
(more GC, better spliced) and the position were read off the labels, so
neither is a fair blind baseline. They show how much of the score a model can
reach without knowing anything about splicing signals. Report them next to
any model's score.

For `Ke_2017_mRNA`, also report the score on the 142 single substitutions,
where position 10 is the wild type's in all but three rows and the GC floor
is 0.03.

## Known confounders

- **Position 10 in `Ke_2017_mRNA`.** Rows with C at position 10 have a median
  score of 2.11, against 0.05 for U (the wild type), 0.22 for A and 0.78 for
  G. `U10C` is in 39% of the rows, and alone it is the second-best of the 142
  single substitutions (2.72). Its presence ranks the rows at Spearman 0.73.
  gb-qc flags the same thing as `Per position nucleotide content` (Fail,
  AU-ROC 0.83, C and U at position 10; the reversed-position check fails
  with it) and `Per sequence dinucleotide content` (Fail, 0.86, CG: `U10C`
  creates one).
- **GC content.** `Per sequence GC content` and
  `Per sequence nucleotide content` fail in `Ke_2017_mRNA` (AU-ROC 0.75 and
  0.77). Most of it is position 10: the GC floor is 0.36 within the rows with
  C there and 0.09 within the others. In `Julien_2016_mRNA` a substitution
  changes the GC count by one at most, and still ranks the variants at 0.45:
  the median score is −1.02 for the 54 that lose a G or C, −0.13 for the 63
  that keep the count and 0.12 for the 72 that gain one.
- **The assay.** The assays differ in length (63 and 51 nt), composition and
  scale. Pooled, gb-qc fails the same checks as for `Ke_2017_mRNA`, which is
  97% of the rows. Per-assay scoring removes this one.
- **Rows listed twice.** gb-qc warns of `Sequence Duplications within Labels`:
  the 26 repeated rows of `Ke_2017_mRNA`. A pair agrees in its score, so it
  can't mislead a score, only weight those variants twice.
- **The number of mutations** is no shortcut here (Spearman −0.01 in
  `Ke_2017_mRNA`), unlike in `rnagym_trna_fitness`.
- **Size.** `Julien_2016_mRNA` has 189 rows, too few for gb-qc's class
  comparisons (it reports Unknown), and it weighs as much in the metric as
  the 5,559 rows of `Ke_2017_mRNA`. Its interval is wide: the GC floor's runs
  from 0.33 to 0.57.
- **Leakage.** With one split, there is no train–test leakage to measure
  within the dataset. A probe fitted on other RNAGym assays should be checked
  against them.

gb-qc was run on the test split as a whole and on each assay
(`evaluate-classes --regression`). `evaluate-splits` has nothing to compare.

## License

The upstream license, where it was read, whether it permits redistribution and
the evidence go in `licence` in `dataset.json`.

- Upstream: CC BY 4.0, as RNAGym's Hugging Face page states for its data.
  Julien et al. 2016 is itself CC BY 4.0. For Ke et al. 2018, the license
  rests on RNAGym's statement (see the note in `dataset.json`). The RNAGym
  code is MIT.
- This dataset: CC BY 4.0. Cite RNAGym and the two assay publications.
