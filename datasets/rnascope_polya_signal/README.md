# rnascope_polya_signal

Classify whether a 206-nt RNA sequence, centred on a candidate six-nucleotide poly(A) motif, carries a true polyadenylation signal or a decoy.

## Biological question

A polyadenylation signal is a six-nucleotide motif, most often AAUAAA, upstream of the 3'-end cleavage site of a transcript. A model that solves this task has to know the signal motifs and the sequence context that makes one functional, because every sequence, true or decoy, has a candidate motif at the same position. In the human training data the decoys carry the same motif variants as the true signals in the same numbers.

## Source

- Publication: https://doi.org/10.1093/bioinformatics/bty991 (DeeReCT-PolyA, Xia et al. 2019, the source of the data). The task comes from the RNA-Scope benchmark (Wang et al., NeurIPS 2025 AI for Science workshop, https://openreview.net/forum?id=lnV3NXpDiC, section 3.3.1 and appendix C.3.1).
- Data: `Polyadenylation-Signal.json` from the RNA-Scope Kaggle release, https://kaggle.com/datasets/b0aeeed2f6b3dfd43c1ab33b58467a466308d056b6868d861ad00e1074ce384d, accessed 2026-12-08. It needs a free Kaggle account, so the build cannot download it; see `source.json`. The human data are the Omni-PolyA set (Magana-Mora et al. 2017). The mouse data are built from the poly(A) sites of Xiao et al. 2016.
- Processing level: L3 task-ready

## Input

One RNA sequence per row, in the alphabet A, C, G, U. Every sequence is exactly 206 nt, with the candidate six-nucleotide motif at positions 101-106. The rows also have a `species` column (human, bl_mouse for strain C57BL/6J, sp_mouse for strain SPRET/EiJ) and a `signal` column with the motif itself. Only `sequence` is the model input.

## Label

`label` is binary. 1 is a true polyadenylation signal and 0 is a decoy. In the human data the true signals are annotated sites and the decoys are sequences from human chromosome 21 with an equal number of pseudo-signals, after excluding all true signals. In the mouse data the true signals are the poly(A) sites found by 3'-end sequencing of mouse fibroblasts. The decoys are genomic sequences of expressed transcripts that lie away from any annotated or experimentally identified poly(A) site, sampled to match the motifs of the true signals.

Train and validation are exactly balanced. The human test set has 3,690 positives and 3,673 decoys. The mouse test sets are about 54% positive. The upstream Omni-PolyA set has 18,786 true human signals and the file has 18,715, 71 fewer. The release does not say why.

## Splits

The release has fixed splits. Train has 22,536 rows and validation 7,514, both human. Test has 78,291 rows: 7,363 human, 37,868 from C57BL/6J and 33,060 from SPRET/EiJ. The paper states that the test sets were filtered with CD-HIT to at most 80% sequence identity with the training set. The test set tests generalisation to unseen sequences and, for the mouse rows, to another species.

## Metric

Accuracy, as in the RNA-Scope paper. The human sets are balanced, so the majority-class baseline is 50%. On the mouse test sets it is about 54%.

## Known confounders

- Sequence duplications within labels (gb-qc class report: Fail). Only 97.1% of the rows survive deduplication (label 0: 50,342 unique of 51,204 rows; label 1: 54,835 unique of 57,137), and the Pass threshold is 100%. 3,164 rows are exact repeats of another row with the same label. By our own count, 3,100 of them are in the SPRET/EiJ test set (9.4% of its rows), and the other splits have under 0.4% repeated rows. A repeated test sequence counts once for every copy, so the test accuracy, mostly on SPRET/EiJ, gives these sequences more weight than the others.

- Duplicate sequences between labels (gb-qc class report: Fail). 217 sequences appear under both labels: identical input with opposite labels, so no model can get both right. By our own count, 216 of them occur once in the C57BL/6J test set and once in the SPRET/EiJ test set, so the same sequence is a true signal in one strain and a decoy in the other. The remaining one occurs in the C57BL/6J test set and in the human training set. In total 433 test rows (0.55%) are affected.

## License

The upstream license, where it was read, whether it permits redistribution and
the evidence go in `licence` in `dataset.json`.

- This dataset: CC BY-NC-SA 4.0, as stated on the RNA-Scope Kaggle release. The original DeeReCT-PolyA data state no license. Recipe only, no data released.