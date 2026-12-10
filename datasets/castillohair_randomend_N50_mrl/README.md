# castillohair_randomend_N50_mrl

The model predicts mean ribosome load (MRL) of reporter mRNA coding for eGFP as proxy for translation based on its 50-nucleotide randomised 5'UTR sequence, preceded by 3 guanines at the 5'end.

## Biological question

A model that solves this task well, needs to learn the sequence determinants of translation initiation. This includes known phenomena, such as upstream open reading frames (uORFs), RNA structures as weell as their interplay.


## Source

- Publication: https://doi.org/10.1038/s41467-024-49508-2
- Data: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE232nnn/GSE232927/suppl/GSE232927%5Fprocessed%5Frandom%5Fend%5Fhek293t%5FN50%5Fr1%2Ecsv%2Egz
- Processing level: L2 curated | L3 task-ready

## Input

Each sequence represents the 50 uniformly random nucleotides directly upstream of the eGFP start codon and shared 3' UTR of a synthetic mRNA reporter construct; written as DNA letters. Each same-length 50-mer is only preceded by "GGG" at the 5'end to attach NGS adapters; the start codon of the eGFP coding sequence follows directly on the 3'end. 

## Label

`rl` column represents the mean ribosome load (MRL) for a given sequence. It is computed as the mean of normalised counts between individual polysome profiling fractions weighted by the anticipated number of ribosomes attached to mRNA reporters in that fraction.

How this column was derived:
1) Isolate mRNA from cells
2) Centrifuge after layering on sucrose cussion in a tube
3) Measure light absorbance and slice cussion to separate absorbance peaks into bins
4) Assign polysome number per bin
5) library-normalise counts within each bin, so they sum to one
6) normalised counts between bins, so they sum to one
7) compute weighted sum (=MRL) of polysome weights and normalised counts between fractions

## Splits

The data is randomly split in train/val/test after filtering to reporters with >=100 UMIs across polysome fractions. Sequence homology is minimal as there is no common evolutionary origin of randomised synthetic reporters.

The original publication does not evaluate models on this dataset.

## Metric

The metric for this task used to evaluate CNNs in the original paper is squared pearson correlation, but Pearson correlation will do as well.

## Known confounders

None known

## License

This dataset: published on GEO, the original publication is shared under CC BY 4.0.
