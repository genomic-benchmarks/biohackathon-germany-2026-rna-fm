"""Recipe for rnascope_splicing_event.

Reads Splicing-Event.json, the RNA-Scope release of the DeepASmRNA splicing
event data, and returns one DataFrame per split.

Each row is one alternative splicing event with a single event type (A3, SE,
RI or A5). `sequence` is the concatenation of sequence1, sequence2 and
sequence3. Train and val are human; test mixes human, Arabidopsis and rice
(see the `species` column).

See "Building a dataset" in datasets/README.md.
"""

import json
from pathlib import Path

import pandas as pd

FILE = "Splicing-Event.json"

# Upstream split names -> names in dataset.json.
SPLITS = {"train": "train", "validation": "val", "test": "test"}

# Upstream event type -> integer code (the upstream type_label).
LABELS = {"A3": 0, "SE": 1, "RI": 2, "A5": 3}

COLUMNS = [
    "sequence",
    "label",
    "species",
    "type",
    "sequence1",
    "sequence2",
    "sequence3",
]


def build(raw_dir: Path) -> dict[str, pd.DataFrame]:
    with open(Path(raw_dir) / FILE, encoding="utf-8") as f:
        df = pd.DataFrame(json.load(f))

    unknown = set(df["split"]) - set(SPLITS)
    if unknown:
        raise ValueError(f"Unexpected split names in {FILE}: {sorted(unknown)}")
    if not (df["type"].map(LABELS) == df["type_label"]).all():
        raise ValueError("type_label does not match type for some rows")

    df = df.rename(columns={"type_label": "label"})

    # Rows keep the order of the upstream file within each split, so the same
    # download always gives the same rows in the same order.
    out = {}
    for upstream, name in SPLITS.items():
        part = df[df["split"] == upstream]
        out[name] = part[COLUMNS].reset_index(drop=True)
    return out