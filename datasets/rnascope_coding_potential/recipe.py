"""Recipe for rnascope_coding_potential.

Reads Coding-Potential.json, the RNA-Scope release of the CPPred coding
potential data, and returns one DataFrame per split.

Each row is one transcript, labelled coding (mRNA, 1) or non-coding (ncRNA, 0).
Train and val are human. Test holds human, mouse, zebrafish, fruit fly and
S. cerevisiae (see the `species` column). test_sorf is the upstream
`test_small` split: CPPred's short-ORF test sets, a subset of test.

Rows are kept as upstream ships them, including duplicate sequences; the
README reports them.

See "Building a dataset" in datasets/README.md.
"""

import json
from pathlib import Path

import pandas as pd

FILE = "Coding-Potential.json"

# Upstream split names -> names in dataset.json.
SPLITS = {"train": "train", "vali": "val", "test": "test", "test_small": "test_sorf"}

# Upstream type -> integer code (the upstream type_id).
LABELS = {"ncrna": 0, "mrna": 1}

SPECIES = {"human", "Mouse", "Zebrafish", "Fruit_fly", "S.cerevisiae"}

COLUMNS = ["sequence", "label", "species", "type"]


def build(raw_dir: Path) -> dict[str, pd.DataFrame]:
    with open(Path(raw_dir) / FILE, encoding="utf-8") as f:
        df = pd.DataFrame(json.load(f))

    unknown = set(df["split"]) - set(SPLITS)
    if unknown:
        raise ValueError(f"Unexpected split names in {FILE}: {sorted(unknown)}")
    unknown = set(df["species"]) - SPECIES
    if unknown:
        raise ValueError(f"Unexpected species in {FILE}: {sorted(unknown)}")
    if not (df["type"].map(LABELS) == df["type_id"]).all():
        raise ValueError("type_id does not match type for some rows")

    df = df.rename(columns={"type_id": "label"})

    # Rows keep the order of the upstream file within each split, so the same
    # download always gives the same rows in the same order.
    out = {}
    for upstream, name in SPLITS.items():
        part = df[df["split"] == upstream]
        out[name] = part[COLUMNS].reset_index(drop=True)
    return out
