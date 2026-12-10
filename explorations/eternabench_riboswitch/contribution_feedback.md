# Feedback on the dataset contribution process

Recorded while adding the scalar EternaBench riboswitch recipe on 29 October 2026.

## What worked

- The template files and build command were sufficient to turn a single pandas table into a loadable collection entry.
- The source checksum, split hashes and metadata validation gave concrete reproducibility checks. A second build from a fresh upstream download reproduced the reviewed sequence hashes and preserved every published label.
- The synthetic planted_gc example correctly exposed its known GC shortcut (AUROC 0.849), independently of the biological dataset.
- Keeping data under ignored data/ and per-model environments separate made it possible to contribute without loading a foundation model.

## Points a newcomer has to resolve

1. **Repository path versus chat workspace.** Downloaded data must go in the repository's data/raw directory. An external exploration download can otherwise be invisible to a contributor looking only in the repository. This was a local workflow mistake, not a flaw in the repository instructions; it was corrected before adding the recipe.
2. **Archive format.** The ZIP has one member with an upstream absolute path and a misleading .json.zip suffix. pandas.read_json with compression="zip" reads it directly; manual extraction or a second unzip is unnecessary. A short example would help.
3. **Dataset cards can contain several tasks.** ChemMapping annotations, filters and licenses do not all apply to riboswitches. Move only the chosen task and retain the remaining candidate, as the guide already requests.
4. **Split choices are scientific choices.** The template asks for a reason but cannot decide which question to test. This contribution uses library-held-out later-round evaluation and explicitly documents FMN-only validation and residual similarity. It does not claim to reproduce EternaFold's own split or to create a cleaned benchmark.
5. **Whole-library separation does not remove all leakage.** The resulting validation comparison is Fail (27/594 queries), with warnings on the two other comparisons. The guide permits documented Fail results; the dataset README now explains all three. Reviewers should consider whether a separately named similarity-cleaned counterpart is wanted.
6. **QC is not entirely Python.** gb-qc was installed, but MMseqs2 was not on PATH. The official binary was placed in ignored data/tools/mmseqs, with version and archive checksum recorded in data/tools/mmseqs_installation.json. No global shell configuration or project Python dependencies were changed.
7. **Nucleotide-index memory overhead.** Even the small synthetic leakage check failed with 2G and 8G limits. It passed at 12G on WSL with about 14 GiB available. Dataset size alone does not predict MMseqs2's index overhead. Mention this when explaining --split-memory-limit; do not interpret this failure as a data-quality result.
8. **Regression QC is median-binarized.** The command's high/low comparison does not replace continuous-label evaluation. The original labels remain continuous in the benchmark.
9. **QC hit identifiers are positional.** Names ending in _test and _train refer to query/target roles, including comparisons involving val. The summary script maps them to the correct loaded split and benchmark IDs, and records the split hashes.
10. **License evidence remains incomplete.** The repository is MIT, but the underlying source-data terms are not fully resolved. The metadata records redistribution=unknown and the contribution is recipe-only; no CC BY permission is inferred. Francesco can raise this follow-up with the lead.

## Review notes

The Python recipe and shared loader preserve the full A/C/G/U input, published log_AR targets and all 7,228 rows. Only the sequence is a model input; other retained columns are provenance. The class report's Pass flags do not remove the split-similarity limitations.

All Git commits, pushes, issue comments and the pull request remain with Francesco. No change is pushed or merged by these scripts.
