"""Describe the published libraries without selecting splits by model scores.

Run from the repository root:
    uv run python explorations/eternabench_riboswitch/analyze_libraries.py

Generated reports stay in ignored data/inspection/eternabench_riboswitch/.
"""
import json
from pathlib import Path

import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data/raw/eternabench_riboswitch/EternaBench_Riboswitch_Filtered_23May2022.json.zip"
OUT = ROOT / "data/inspection/eternabench_riboswitch"


def correlation(x, y):
    if x.nunique() < 2 or y.nunique() < 2:
        return None
    return float(spearmanr(x, y).statistic)


def describe(frame):
    y = frame["log_AR"]
    return {
        "rows": len(frame),
        "ligands": {str(k): int(v) for k, v in frame["ligand"].value_counts().items()},
        "switch_types": {str(k): int(v) for k, v in frame["switch"].value_counts().items()},
        "mean_log_AR": float(y.mean()),
        "median_log_AR": float(y.median()),
        "sd_log_AR": float(y.std()),
        "quantiles_log_AR": {str(q): float(y.quantile(q)) for q in [0, .05, .25, .75, .95, 1]},
        "fraction_AR_above_one": float((y > 0).mean()),
        "length_min": int(frame["length"].min()),
        "length_max": int(frame["length"].max()),
        "mean_gc": float(frame["gc"].mean()),
        "spearman_gc_log_AR": correlation(frame["gc"], y),
        "spearman_length_log_AR": correlation(frame["length"], y),
    }


def main():
    frame = pd.read_json(RAW, compression="zip")
    frame["length"] = frame["sequence"].str.len()
    frame["gc"] = frame["sequence"].str.count("[GC]") / frame["length"]
    groups = {str(name): describe(group) for name, group in frame.groupby("Dataset", sort=True)}
    report = {
        "overall": describe(frame),
        "libraries": groups,
        "ligands": {str(name): describe(group) for name, group in frame.groupby("ligand", sort=True)},
        "switch_types": {str(name): describe(group) for name, group in frame.groupby("switch", sort=True)},
        "exact_duplicate_sequence_rows": int(frame["sequence"].duplicated().sum()),
        "constant_columns": [name for name in frame if frame[name].nunique(dropna=False) == 1],
        "note": "Exploratory summaries of the whole published table. No model or test performance was used to choose splits. Shared motifs and similar designs still require a sequence-similarity check.",
    }
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "library_analysis.json").write_text(json.dumps(report, indent=2) + "\n")
    lines = ["# Library analysis", "", "Computed from the pinned source, before selecting the splits.", "",
             "| Library | Rows | ON | OFF | Mean log_AR | Median log_AR | Mean GC | Length |",
             "|---|---:|---:|---:|---:|---:|---:|---|"]
    for name, stats in groups.items():
        switches = stats["switch_types"]
        lines.append(f"| {name} | {stats['rows']} | {switches.get('ON', 0)} | {switches.get('OFF', 0)} | {stats['mean_log_AR']:.3f} | {stats['median_log_AR']:.3f} | {stats['mean_gc']:.3f} | {stats['length_min']}-{stats['length_max']} |")
    lines += ["", "These are descriptions, not model performance results. Library-level differences may reflect both design biology and experimental effects.", ""]
    (OUT / "library_analysis.md").write_text("\n".join(lines))
    print("\n".join(lines))
    print("Overall GC and length correlations:", report["overall"]["spearman_gc_log_AR"], report["overall"]["spearman_length_log_AR"])


if __name__ == "__main__":
    main()
