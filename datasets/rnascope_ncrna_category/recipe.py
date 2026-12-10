"""Recipe for rnascope_ncrna_category.

Reads ncRNA-Category-Classification.json, the RNA-Scope release of the NCYPred
non-coding RNA data, and returns one DataFrame per split.

Each row is a short non-coding RNA sequence with one of 13 category labels
(tRNA, 5S rRNA, miRNA, riboswitch, ribozyme, Y RNA and others). `source_id`
is the upstream sequence identifier. Sequences are kept as the release gives them.

See "Building a dataset" in datasets/README.md.
"""

import json
from pathlib import Path

import pandas as pd

FILE = "ncRNA-Category-Classification.json"

# Upstream split names -> names in dataset.json.
SPLITS = {"train": "train", "validation": "val", "test": "test"}

# Upstream category -> integer code (the upstream label_id).
LABELS = {
    "5S-rRNA": 0,
    "CD-box": 1,
    "Riboswitch": 2,
    "HACA-box": 3,
    "tRNA": 4,
    "miRNA": 5,
    "Leader": 6,
    "5.8S-rRNA": 7,
    "Intron-gp-II": 8,
    "Intron-gp-I": 9,
    "Y-RNA": 10,
    "Ribozyme": 11,
    "Y-RNA-like": 12,
}

COLUMNS = ["sequence", "label", "source_id"]


def build(raw_dir: Path) -> dict[str, pd.DataFrame]:
    with open(Path(raw_dir) / FILE, encoding="utf-8") as f:
        df = pd.DataFrame(json.load(f))

    unknown = set(df["split"]) - set(SPLITS)
    if unknown:
        raise ValueError(f"Unexpected split names in {FILE}: {sorted(unknown)}")
    if not (df["label"].map(LABELS) == df["label_id"]).all():
        raise ValueError("label_id does not match label for some rows")

    # The build step adds its own `id` column, so the upstream identifier is
    # kept as `source_id`.
    df = df.drop(columns="label").rename(
        columns={"label_id": "label", "id": "source_id"}
    )

    # Rows keep the order of the upstream file within each split, so the same
    # download always gives the same rows in the same order.
    out = {}
    for upstream, name in SPLITS.items():
        part = df[df["split"] == upstream]
        out[name] = part[COLUMNS].reset_index(drop=True)
    return out