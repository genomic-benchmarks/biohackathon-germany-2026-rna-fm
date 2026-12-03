"""Build the scalar EternaBench riboswitch task from the pinned filtered table.

Keep whole libraries together. Preserve the published RNA alphabet and log_AR;
never recalculate the label from the rounded binding constants. The shared build
step downloads and checks the archive, adds benchmark IDs and writes the splits.
"""

import numpy as np
import pandas as pd

FILENAME = "EternaBench_Riboswitch_Filtered_23May2022.json.zip"
SPLIT_LIBRARIES = {
    "train": ("Ribologic_FMN", "Ribologic_Theo", "Ribologic_Trp",
              "1_FMN", "2_FMN", "3_FMN", "4_FMN", "5_FMN"),
    "val": ("6_FMN",),
    "test": ("7_FMN", "8_Theo", "8_Trp"),
}
# The shared interface exposes only sequence as a model input. The remaining
# columns support provenance, grouped analyses and interpretation, not features.
COLUMNS = ("sequence", "label", "source_row", "Dataset", "ligand", "switch",
           "Activation Ratio", "KDON", "KDOFF", "Design", "Player", "Puzzle_Name",
           "puzzle")


def build(raw_dir):
    frame = pd.read_json(raw_dir / FILENAME, compression="zip")
    required = {"sequence", "log_AR", "Dataset", "ligand", "switch"}
    if frame[list(required)].isna().any().any():
        raise ValueError("A required sequence, target or grouping field is missing")
    if not frame["sequence"].str.fullmatch("[ACGU]+").all():
        raise ValueError("Expected the published A/C/G/U sequences unchanged")
    if not np.isfinite(frame["log_AR"].to_numpy(dtype=float)).all():
        raise ValueError("log_AR must be finite")
    if frame["sequence"].duplicated().any():
        raise ValueError("The filtered source unexpectedly contains exact duplicates")
    expected = {library for libraries in SPLIT_LIBRARIES.values() for library in libraries}
    if set(frame["Dataset"]) != expected:
        raise ValueError("Source libraries differ from the documented split assignment")

    # Preserve the original JSON row key, distinct from the new benchmark ID.
    # Numeric sorting fixes row order independently of pandas JSON index inference.
    frame["source_row"] = frame.index.astype("int64")
    frame = frame.rename(columns={"log_AR": "label"}).sort_values("source_row", kind="stable")
    return {
        split: frame.loc[frame["Dataset"].isin(libraries), list(COLUMNS)].reset_index(drop=True)
        for split, libraries in SPLIT_LIBRARIES.items()
    }
