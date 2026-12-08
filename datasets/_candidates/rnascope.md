# RNA-Scope (RNAscope benchmark)

A benchmark suite of about 15 RNA tasks (structure, interaction, function) for RNA language models, not a single dataset; what is predicted from what depends on which task the proposer means.

**Status:** partly identified. The data release is on Kaggle (https://kaggle.com/datasets/b0aeeed2f6b3dfd43c1ab33b58467a466308d056b6868d861ad00e1074ce384d). The splicing event task is built as `rnascope_splicing_event` (see `datasets/rnascope_splicing_event/`). The other tasks are not yet carded.

## Biological question
Not applicable until a task is chosen. By the abstract, the suite probes whether pretrained RNA/DNA language models capture RNA structure, interactions and function, and whether they generalize "across RNA families, target contexts, and environmental features".

## Source
- Publication: Hui Wang, Wenjun Lin, Hongwang Xiao, Qiwei Ye, Yaqing Zhang, "RNA-Scope: Benchmarking RNA Language Models for RNA Sequence Understanding", NeurIPS 2025 Workshop "AI for Science: The Reach and Limits of AI for Scientific Discovery" (https://neurips.cc/virtual/2025/loc/san-diego/125840). OpenReview: https://openreview.net/forum?id=lnV3NXpDiC (PDF also at https://openreview.net/pdf/792ce30329ef7f12a73dbaf4726bf5f50dbc6328.pdf). No DOI found; not found on arXiv (arXiv API title search, 2026-09-25). TODO: open the OpenReview PDF in a browser (it is behind a bot challenge for scripted access).
- Data: Kaggle release (see Status). Each task is a JSON file; `Splicing-Event.json` is done.
- Processing level: TODO — unknown until the data release is found.

## Input
TODO: unknown. The abstract says the benchmark assesses "RNA and DNA pLMs" with classifier heads (simple MLP, shallow CNN, ResNet) over 15 core tasks and 1,253 experiments (search-result summaries of the OpenReview/NeurIPS pages; not read from the PDF).

## Label
TODO: unknown. The task families are structure prediction, interaction classification and function characterization, so they probably mix per-nucleotide (structure), binary (interaction) and regression (function) labels.

## Task type
TODO: depends on the task. Likely a mix of Token classification / Multi-label classification (nucleotide-level) for structure, Binary classification for interactions and Regression for function. Only the binary and regression tasks would fit the current QC tool.

## Splits
TODO: unknown. The abstract stresses generalization across RNA families and "target contexts", which suggests family- or target-held-out splits; worth checking, since that is relevant to leakage.

## Metric
TODO: unknown ("diverse evaluation metrics", per the abstract).

## Known confounders
Not assessable. If it re-packages existing datasets (as BEACON does), the confounders are those of the upstream datasets, and the card should be written for the upstream dataset instead.

## License
Not stated: no license found; the paper PDF and any code release could not be accessed (see Source).

## Triage notes
- Size: TODO
- Format: TODO
- Effort: unknown; probably painful for now, since there's no public data release found and the paper is a workshop paper.
- Open questions:
  - Did the proposer mean this RNA-Scope benchmark, or something else (the RNAscope in-situ hybridization assay is an imaging technology and not a sequence benchmark)?
  - Which of its tasks is wanted, and what is the upstream dataset? If it's an interaction task, it may overlap with eCLIP/RNAcompete.
  - Is there a code/data release (GitHub, Zenodo, Hugging Face), and under what license?
  - Is there a later full paper (e.g. NeurIPS Datasets & Benchmarks, a journal) with a task list?
