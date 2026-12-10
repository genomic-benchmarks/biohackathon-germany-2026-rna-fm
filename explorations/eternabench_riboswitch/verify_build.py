"""Verify that building/loading preserves rows, labels and library boundaries.

Run: uv run python -m explorations.eternabench_riboswitch.verify_build
This checks the actual published data, not a mirror of recipe implementation.
"""
import argparse
from itertools import combinations
import os
import subprocess
import sys
import tempfile
import json

import numpy as np
import pandas as pd

from shared.build import run_recipe
from shared.data import ROOT, data_root, load_dataset
from shared.split_hash import split_hash

NAME = "eternabench_riboswitch"
COLLECTION = "denbi-rna-fm"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fresh-download", action="store_true")
    if parser.parse_args().fresh_download:
        with tempfile.TemporaryDirectory(prefix="eternabench-fresh-") as folder:
            env = {**os.environ, "HACKATHON_DATA": folder}
            subprocess.run([sys.executable, "-m", "shared.build", NAME], cwd=ROOT, env=env, check=True)
            subprocess.run([sys.executable, "-m", "explorations.eternabench_riboswitch.verify_build"], cwd=ROOT, env=env, check=True)
        print("Fresh upstream download rebuilt and verified successfully")
        return
    recipe_dir = ROOT / "datasets" / NAME
    raw = data_root() / "raw" / NAME
    source_file = json.loads((recipe_dir / "source.json").read_text())[0]["file"]
    source = pd.read_json(raw / source_file, compression="zip")
    source.index = source.index.astype("int64")
    pinned = json.loads((recipe_dir / "split_hashes.json").read_text())
    first = run_recipe(NAME, raw)
    second = run_recipe(NAME, raw)
    loaded = {}
    for split in ("train", "val", "test"):
        pd.testing.assert_frame_equal(first[split], second[split])
        frame = load_dataset(COLLECTION, NAME, split)
        loaded[split] = frame
        assert frame["id"].is_unique, "Benchmark IDs must be unique"
        assert split_hash(frame, ["sequence"]) == pinned[split], "Sequence hash changed"
        rows = source.loc[frame["source_row"].astype("int64")]
        assert frame["sequence"].tolist() == rows["sequence"].tolist(), "Sequences changed"
        assert frame["Dataset"].tolist() == rows["Dataset"].tolist(), "Library provenance changed"
        assert frame["switch"].tolist() == rows["switch"].tolist(), "Design category changed"
        assert frame["ligand"].tolist() == rows["ligand"].tolist(), "Ligand changed"
        np.testing.assert_allclose(frame["label"], rows["log_AR"], rtol=0, atol=1e-12)
        assert np.isfinite(frame["label"]).all(), "Non-finite target"
        print(f"{split}: {len(frame)} rows; preserved labels, sequences, provenance and hash")
    for a, b in combinations(loaded, 2):
        for column in ("source_row", "sequence", "Dataset", "id"):
            assert set(loaded[a][column]).isdisjoint(loaded[b][column]), f"Overlap: {a}/{b}/{column}"
    keys = pd.concat(loaded.values(), ignore_index=True)["source_row"].astype("int64")
    assert keys.is_unique and set(keys) == set(source.index), "A source row was lost or repeated"
    assert sum(map(len, loaded.values())) == len(source), "Row count changed"
    print(f"Verified all {len(source)} source rows exactly once, deterministic recipes and disjoint libraries")


if __name__ == "__main__":
    main()
