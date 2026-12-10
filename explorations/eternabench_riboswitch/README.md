# EternaBench riboswitch exploration

These scripts inspect the pinned source and validate the dataset contribution. They do not train a foundation model or select splits by test performance. Run from the repository root in WSL.

## Commands

```bash
uv run python explorations/eternabench_riboswitch/inspect_riboswitch.py
uv run python explorations/eternabench_riboswitch/check_measurements.py
uv run python explorations/eternabench_riboswitch/analyze_libraries.py
uv run python -m shared.build eternabench_riboswitch
uv run python -m explorations.eternabench_riboswitch.verify_build --fresh-download
uv run python -m explorations.eternabench_riboswitch.run_qc eternabench_riboswitch
uv run python -m explorations.eternabench_riboswitch.summarize_qc
```

- `inspect_riboswitch.py`: source checksum, columns, missingness and examples. This exploratory script can download the pinned source. The actual recipe never downloads anything itself.
- `check_measurements.py`: verify the published logarithms and intended-state binding-constant mapping; record numerical differences without replacing labels.
- `analyze_libraries.py`: library, ligand and design-category sizes; label distributions; GC/length descriptions and rank correlations. Descriptive target summaries were inspected before choosing the split; no model scores were used.
- `verify_build.py`: verify source-row coverage exactly once, unchanged sequences/targets/context, deterministic recipe calls, stored split hashes, and disjoint libraries and exact sequences after loading through the shared interface.
- `run_qc.py`: build the selected dataset and run class QC plus all three split comparisons. Use `planted_gc` first to validate tool installation. It uses the existing `gb-qc` command and MMseqs2 on PATH, or a local binary at `data/tools/mmseqs/bin/mmseqs`. Reports, logs and exact commands go in `data/qc/`. A failed split search can be retried with `--skip-classes` to reuse an existing class report.

- `summarize_qc.py`: summarize existing class/split reports, map query/target positions to benchmark IDs and libraries, and create the local ZIP for review. It does not rerun QC.

No additional project Python dependencies are needed. MMseqs2 is a separate native executable, as CONTRIBUTING.md describes. The runner uses two threads and a 12G prefilter memory limit; initial 2G and 8G limits failed even on the synthetic example because MMseqs2's fixed index would not fit. This WSL environment had about 14 GiB available when the check ran. Adjust deliberately for other machines rather than treating memory failures as dataset failures.

## Files to read

- [Dataset card and split rationale](../../datasets/eternabench_riboswitch/README.md).
- [Measurement explanations and all-column guide](measurement_notes.md).
- [Contribution-process feedback](contribution_feedback.md).

## Outputs

Only scripts and explanatory documents belong in Git. Generated files are under ignored `data/`:

- `raw/eternabench_riboswitch/`: unchanged source archive.
- `inspection/eternabench_riboswitch/`: JSON inspection and measurement checks, plus the library analysis as JSON/Markdown.
- `denbi-rna-fm/`: benchmark splits and collection metadata.
- `qc/eternabench_riboswitch/`: HTML/CSV QC reports, logs, command manifest and report archive.

## Split rationale

Whole libraries stay together. Training uses RiboLogic and player rounds 1-5; validation is round 6; testing uses rounds 7-8. Counts are 4,738 / 594 / 1,896. Validation is FMN-only: with only two theophylline libraries and two tryptophan libraries, all three splits cannot represent every ligand while maintaining library separation. The fixed assignment tests later-library transfer and retains all source rows. It is not claimed to remove all sequence similarity or to recreate EternaFold's own splits.
