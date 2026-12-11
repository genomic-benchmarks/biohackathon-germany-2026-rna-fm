"""Recipe for rnascope_grna_efficiency.

Reads gRNA-Efficiency.json, the RNA-Scope release of eleven public CRISPR-Cas9
on-target efficiency datasets, and returns one DataFrame per split.

Each row is one guide: a 30-mer in the Doench layout (4 nt upstream, the 20 nt
protospacer, the NGG PAM at positions 25-27, 3 nt downstream) and the measured
efficiency of that guide in one experiment.

Train and val hold the same five datasets; the six test datasets are other cell
lines and organisms, so the task is generalisation to an unseen experiment. The
source dataset stays in the `dataset` column, because each one measured
efficiency on its own scale and the scores must not be pooled across them. The
README reports the scales.

Scores are kept as upstream ships them, as are the few guides that appear in
more than one dataset; the README reports them.

See "Building a dataset" in datasets/README.md.
"""

import json
from pathlib import Path

import pandas as pd

FILE = "gRNA-Efficiency.json"

# Upstream split names -> names in dataset.json.
SPLITS = {"train": "train", "validation": "val", "test": "test"}

# The source datasets, by the split they belong to upstream.
DATASETS = {
    "train": {"Chari_293t", "Doench_hg", "Doench_mel4", "Moreno-Mateos",
              "Wang-Xu_hl60"},
    "val": {"Chari_293t", "Doench_hg", "Doench_mel4", "Moreno-Mateos",
            "Wang-Xu_hl60"},
    "test": {"Gagnon", "Koike-Yusa", "Labuhn", "Shalem", "Shkumatava",
             "Xi Xiang"},
}

SEQUENCE_LENGTH = 30  # every guide, in all eleven datasets
BASES = set("ACGU")

COLUMNS = ["sequence", "score", "dataset"]


def build(raw_dir: Path) -> dict[str, pd.DataFrame]:
    with open(Path(raw_dir) / FILE, encoding="utf-8") as f:
        df = pd.DataFrame(json.load(f))

    unknown = set(df["split"]) - set(SPLITS)
    if unknown:
        raise ValueError(f"Unexpected split names in {FILE}: {sorted(unknown)}")
    lengths = set(df["sequence"].str.len())
    if lengths != {SEQUENCE_LENGTH}:
        raise ValueError(f"Expected {SEQUENCE_LENGTH} nt guides in {FILE}, "
                         f"found lengths {sorted(lengths)}")
    letters = set("".join(df["sequence"].unique()))
    if not letters <= BASES:
        raise ValueError(f"Unexpected bases in {FILE}: {sorted(letters - BASES)}")
    if not df["score"].map(lambda value: isinstance(value, (int, float))).all():
        raise ValueError(f"Some scores in {FILE} are not numbers")

    # Rows keep the order of the upstream file within each split, so the same
    # download always gives the same rows in the same order.
    out = {}
    for upstream, name in SPLITS.items():
        part = df[df["split"] == upstream]
        found = set(part["dataset"])
        if found != DATASETS[name]:
            missing = sorted(DATASETS[name] - found)
            extra = sorted(found - DATASETS[name])
            raise ValueError(
                f"The {upstream} split of {FILE} does not hold the expected "
                f"source datasets: missing {missing}, unexpected {extra}")
        out[name] = part[COLUMNS].reset_index(drop=True)
    return out
