"""Summarize existing QC reports, map similarity hits to benchmark IDs and zip them.

Run: uv run python -m explorations.eternabench_riboswitch.summarize_qc
No QC commands or model evaluations are rerun by this script.
"""
from collections import Counter
import csv
import json
from pathlib import Path
import re
import shutil
import subprocess
import zipfile

import pandas as pd

from shared.data import ROOT, data_root, load_dataset

NAME = "eternabench_riboswitch"
COLLECTION = "denbi-rna-fm"
MAIN_CHECKS = {
    "Unique bases", "Sequence Duplications within Labels", "Duplicate Sequences between Labels",
    "Sequence lengths", "Per sequence GC content", "Per sequence nucleotide content",
    "Per sequence dinucleotide content", "Per position nucleotide content",
    "Per position reversed nucleotide content",
}


def position(identifier, suffix):
    match = re.fullmatch(r"seq_(\d+)_" + suffix, identifier)
    if match is None:
        raise ValueError(f"Unexpected gb-qc row identifier: {identifier}")
    return int(match.group(1))


def main():
    folder = data_root() / "qc" / NAME
    manifest = json.loads((folder / "commands.json").read_text())
    if set(manifest["completed"]) != {"classes", "train_vs_test", "train_vs_val", "val_vs_test"}:
        raise ValueError("Complete class and all three split checks before summarizing")
    with (folder / "class/sequence/high_vs_low/gb-qc-report.csv").open() as handle:
        class_rows = list(csv.DictReader(handle))
    class_summary = [row for row in class_rows if row["Check"] in MAIN_CHECKS]
    tables = {split: load_dataset(COLLECTION, NAME, split) for split in ("train", "val", "test")}
    comparisons = {}
    for target_split, query_split in [("train", "test"), ("train", "val"), ("val", "test")]:
        path = folder / "split/sequence" / f"{NAME}_{target_split}_vs_{NAME}_{query_split}"
        with (path / "gb-qc-report.csv").open() as handle:
            reported = next(csv.DictReader(handle))
        hits = pd.read_csv(path / "mmseqs/mmseqs2_search_result.tsv", sep="\t")
        hits = hits.loc[hits["min_cov*pident"] >= 90].copy()
        mapped = []
        for _, hit in hits.iterrows():
            query = tables[query_split].iloc[position(hit["query"], "test")]
            target = tables[target_split].iloc[position(hit["target"], "train")]
            mapped.append({
                "query_id": str(query["id"]), "query_source_row": int(query["source_row"]),
                "query_library": str(query["Dataset"]), "target_id": str(target["id"]),
                "target_source_row": int(target["source_row"]), "target_library": str(target["Dataset"]),
                "query_coverage": float(hit["qcov"]), "target_coverage": float(hit["tcov"]),
                "percent_identity": float(hit["pident"]),
                "coverage_adjusted_similarity": float(hit["min_cov*pident"]),
            })
        query_ids = {row["query_id"] for row in mapped}
        target_ids = {row["target_id"] for row in mapped}
        comparisons[f"{target_split}_vs_{query_split}"] = {
            "query_split": query_split, "target_split": target_split,
            "flag": reported["Flag"], "flagged_query_rows": len(query_ids),
            "query_rows": len(tables[query_split]), "flagged_target_rows": len(target_ids),
            "target_rows": len(tables[target_split]),
            "query_percent": 100 * len(query_ids) / len(tables[query_split]),
            "target_percent": 100 * len(target_ids) / len(tables[target_split]),
            "reported_query_percent": reported["Percentage of leaked queries"],
            "reported_target_percent": reported["Percentage of leaked targets"],
            "hits": mapped,
        }
    qc_path = Path(shutil.which("gb-qc")).resolve()
    qc_python = qc_path.parent / "python"
    version = subprocess.run([str(qc_python), "-c", "import importlib.metadata; print(importlib.metadata.version('genomic-benchmarks-qc'))"],
                             text=True, capture_output=True, check=True).stdout.strip()
    summary = {
        "gb_qc_version": version, "mmseqs_version": manifest["mmseqs_version"],
        "split_hashes": json.loads((ROOT / "datasets" / NAME / "split_hashes.json").read_text()),
        "class_summary": class_summary,
        "class_all_row_flags": dict(Counter(row["Flag"] for row in class_rows)),
        "similarity_definition": "min(query coverage, target coverage) * percent identity >= 90",
        "split_comparisons": comparisons,
        "caveat": "Median-binarized class QC and heuristic sequence search do not certify that a benchmark is free of confounding or related designs. Source labels were preserved; no rows were removed after QC.",
    }
    (folder / "qc_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    lines = ["# EternaBench riboswitch QC", "", f"gb-qc {version}; MMseqs2 {manifest['mmseqs_version']}.", "",
             "## Class checks", "", "Continuous labels are split at the pooled median for this diagnostic only; the dataset labels remain continuous.", "",
             "| Check | Flag | AUROC |", "|---|---|---:|"]
    for row in class_summary:
        value = row.get("AU-ROC", "")
        lines.append(f"| {row['Check']} | {row['Flag']} | {float(value):.3f} |" if value else f"| {row['Check']} | {row['Flag']} | - |")
    lines += ["", "Short tail positions with insufficient coverage can be Unknown even when the main per-position summary is Pass.", "",
              "## Split similarity", "", "Similarity = min(query coverage, target coverage) x percent identity; threshold 90.", "",
              "| Query split | Searched against | Flagged query rows | Percent | Flag |", "|---|---|---:|---:|---|"]
    for comparison in comparisons.values():
        lines.append(f"| {comparison['query_split']} | {comparison['target_split']} | {comparison['flagged_query_rows']}/{comparison['query_rows']} | {comparison['query_percent']:.2f}% | {comparison['flag']} |")
    lines += ["", "Whole libraries are disjoint, but some related sequences cross those boundaries. Keep this limitation visible when interpreting model scores. Exact query/target benchmark IDs, source rows, libraries and alignment scores are in qc_summary.json.",
              "", "The raw search identifiers ending in _test/_train refer to query/target roles inside gb-qc, even when the actual split is val. This summary maps positions back to the correct benchmark tables.", ""]
    (folder / "qc_summary.md").write_text("\n".join(lines))
    archive = folder.parent / f"{NAME}_qc.zip"
    with zipfile.ZipFile(archive, "w", compression=zipfile.ZIP_DEFLATED) as out:
        for path in sorted(folder.rglob("*")):
            if path.is_file():
                out.write(path, path.relative_to(folder.parent))
    print("\n".join(lines))
    print(f"Report archive: {archive}")


if __name__ == "__main__":
    main()
