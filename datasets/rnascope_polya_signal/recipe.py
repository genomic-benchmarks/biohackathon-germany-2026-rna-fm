"""Recipe for rnascope_polya_signal.

Reads Polyadenylation-Signal.json, the RNA-Scope release of the DeeReCT-PolyA
poly(A) signal data, and returns one DataFrame per split.

Each row is a 206-nt RNA sequence with a six-nucleotide candidate signal at
positions 101-106. The label says whether it is a true polyadenylation signal
(1) or a decoy (0). Train and val are human; test mixes human and two mouse
strains (see the `species` column).

See "Building a dataset" in datasets/README.md.
"""

import json
from pathlib import Path

import pandas as pd

FILE = "Polyadenylation-Signal.json"

# Upstream split names -> names in dataset.json.
SPLITS = {"train": "train", "validation": "val", "test": "test"}

# Upstream label text -> integer code (the upstream label_int).
LABELS = {"negative": 0, "positive": 1}

COLUMNS = ["sequence", "label", "species", "signal"]


def build(raw_dir: Path) -> dict[str, pd.DataFrame]:
    with open(Path(raw_dir) / FILE, encoding="utf-8") as f:
        df = pd.DataFrame(json.load(f))

    unknown = set(df["split"]) - set(SPLITS)
    if unknown:
        raise ValueError(f"Unexpected split names in {FILE}: {sorted(unknown)}")
    if not (df["label"].map(LABELS) == df["label_int"]).all():
        raise ValueError("label_int does not match label for some rows")

    df = df.drop(columns="label").rename(columns={"label_int": "label"}).assign(
        # The upstream `category` carries a "pos"/"neg" prefix in the mouse
        # rows, which spells out the label. Keep only the six-nucleotide
        # signal itself.
        signal=lambda d: d["category"].str.replace(r"^(pos|neg)", "", regex=True)
    )

    # Rows keep the order of the upstream file within each split, so the same
    # download always gives the same rows in the same order.
    out = {}
    for upstream, name in SPLITS.items():
        part = df[df["split"] == upstream]
        out[name] = part[COLUMNS].reset_index(drop=True)
    return out
