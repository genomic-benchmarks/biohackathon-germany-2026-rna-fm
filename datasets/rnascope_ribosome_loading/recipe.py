"""Recipe for rnascope_ribosome_loading.

Reads Ribosome-Loading.json, the RNA-Scope release of the 5' UTR polysome
profiling data from Castillo-Hair et al. (HepG2 cells), and returns one
DataFrame per split.

Each row is a 50-nt 5' UTR sequence with its mean ribosome load (MRL), a
continuous value, as `label`. `reads` is the sequencing read count that the
release used to build the splits (the top 20,000 sequences by reads form the
test set, the next 10,000 the validation set); it is kept as a column but is
not a model input. Sequences are kept as the release gives them.

See "Building a dataset" in datasets/README.md.
"""
import json
from pathlib import Path
import pandas as pd

FILE = "Ribosome-Loading.json"
SPLITS = {"train": "train", "validation": "val", "test": "test"}
COLUMNS = ["sequence", "label", "reads"]

def build(raw_dir: Path) -> dict[str, pd.DataFrame]:
    with open(Path(raw_dir) / FILE, encoding="utf-8") as f:
        df = pd.DataFrame(json.load(f))
    unknown = set(df["split"]) - set(SPLITS)
    if unknown:
        raise ValueError(f"Unexpected split names in {FILE}: {sorted(unknown)}")
    df = df.rename(columns={"mrl": "label"})
    out = {}
    for upstream, name in SPLITS.items():
        part = df[df["split"] == upstream]
        out[name] = part[COLUMNS].reset_index(drop=True)
    return out