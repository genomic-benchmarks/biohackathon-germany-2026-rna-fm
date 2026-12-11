"""The build step: turns a recipe into a dataset in the data root, as "Building
a dataset" in datasets/README.md says. Run it from the repository root:

    uv run python -m shared.build <dataset_name>

Not yet: Parquet. It stops on a column that holds lists.
"""

import argparse
import hashlib
import importlib.util
import json
import shutil
import sys
import urllib.request
from contextlib import contextmanager

try:
    import fcntl
except ImportError:  # Windows: no lock, so build one dataset at a time there
    fcntl = None

import numpy as np
import pandas as pd
from genomic_benchmarks_data import write_split
from jsonschema import Draft202012Validator

from shared.data import ROOT, data_root
from shared.split_hash import split_hash

DATASETS = ROOT / "datasets"


def read_json(path):
    return json.loads(path.read_text())


def sha256(path):
    """The SHA-256 of a file."""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def download(sources, raw_dir):
    """Downloads each file in source.json that raw_dir doesn't have yet, and
    checks the SHA-256 of each."""
    raw_dir.mkdir(parents=True, exist_ok=True)
    for source in sources:
        path = raw_dir / source["file"]
        if not path.exists():
            print(f"downloading {source['url']}")
            partial = path.with_name(path.name + ".part")
            with urllib.request.urlopen(source["url"]) as response, open(partial, "wb") as out:
                shutil.copyfileobj(response, out)
            partial.replace(path)
        if sha256(path) != source["sha256"]:
            sys.exit(f"{path}: the SHA-256 differs from source.json. If upstream "
                     "changed the file, review the change and update source.json. "
                     "To download the file again, delete it.")


def run_recipe(name, raw_dir):
    """Calls build(raw_dir) in the recipe, which is loaded by its file path."""
    spec = importlib.util.spec_from_file_location(f"recipe_{name}",
                                                  DATASETS / name / "recipe.py")
    recipe = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(recipe)
    return recipe.build(raw_dir)


def check_tables(tables, entry):
    """Stops unless build() returned one table per split, each with the columns
    that dataset.json names and none with id or row_index. The label of a
    classification task holds integer codes that label_categories names."""
    if not isinstance(tables, dict) or sorted(tables) != sorted(entry["splits"]):
        sys.exit(f"build() must return one table per split: {', '.join(entry['splits'])}")
    if not isinstance(entry["label_col"], str):
        sys.exit("not yet: a dataset with more than one label column")
    for split, table in tables.items():
        if not isinstance(table, pd.DataFrame):
            sys.exit(f"build() returned a {type(table).__name__} for {split}, not a DataFrame")
        missing = [column for column in [*entry["seq_col"], entry["label_col"]]
                   if column not in table.columns]
        if missing:
            sys.exit(f"{split} has no column {', '.join(missing)}")
        if {"id", "row_index"} & set(table.columns):
            sys.exit(f"{split} has id or row_index: the build step adds them")
        for column in table.columns:
            if table[column].dtype == object and table[column].map(
                    lambda value: isinstance(value, (list, tuple, np.ndarray))).any():
                sys.exit(f"not yet: {column} in {split} holds lists, which need Parquet")
        label = table[entry["label_col"]]
        named = set(entry.get("label_categories") or {})
        if "classification" in entry["task_type"] and not (
                pd.api.types.is_integer_dtype(label)
                and {str(code) for code in label.unique()} <= named):
            sys.exit(f"{entry['label_col']} in {split} must hold integer codes, such as 0 "
                     "and 1, that label_categories in dataset.json names")


def check_groups(tables, entry):
    """Stops unless the column that group_col names is in every split, has a
    value in every row, and has no value in two splits. Rows that share a
    group are not independent, so a group in two splits leaks between them."""
    column = entry.get("group_col")
    if column is None:
        return
    if column in [*entry["seq_col"], entry["label_col"]]:
        sys.exit(f"group_col is {column}, a sequence or label column")
    split_of = {}
    for split, table in tables.items():
        if column not in table.columns:
            sys.exit(f"{split} has no column {column}, which group_col names")
        if table[column].isna().any():
            sys.exit(f"{column} in {split} has rows without a group: give a row that "
                     "belongs to no group a group of its own")
        for group in table[column].unique().tolist():
            if split_of.setdefault(group, split) != split:
                sys.exit(f"the group {group!r} of {column} is in {split_of[group]} and in "
                         f"{split}: every row of a group belongs in one split")


def check_split_hashes(name, tables, entry):
    """Compares the split_hash of each split with split_hashes.json, or writes
    the file if the recipe has none."""
    hashes = {split: split_hash(tables[split], entry["seq_col"])
              for split in entry["splits"]}
    path = DATASETS / name / "split_hashes.json"
    if not path.is_file():
        path.write_text(json.dumps(hashes, indent=2) + "\n")
        print(f"wrote {path.relative_to(ROOT)}: review the build, then commit it")
        return
    pinned = read_json(path)
    differ = [split for split in entry["splits"] if pinned.get(split) != hashes[split]]
    if differ:
        sys.exit(f"the rows of {', '.join(differ)} differ from split_hashes.json: the "
                 "upstream data or the recipe changed. To change the rows on purpose, "
                 "delete split_hashes.json and build again. If the dataset is already "
                 "merged, also raise major_version in dataset.json.")


def describe(table, entry, path):
    """The split's entry in split_metadata, from the table as written to path."""
    label = table[entry["label_col"]]
    if "classification" in entry["task_type"]:
        labels = sorted(label.unique().tolist())
        ratios = label.value_counts(normalize=True).sort_index()
        class_ratio = {str(int(value)): round(float(ratio), 2)
                       for value, ratio in ratios.items()}
    else:
        labels = {"min": float(label.min()), "max": float(label.max()),
                  "median": float(label.median())}
        class_ratio = None
    lengths = {column: table[column].str.len() for column in entry["seq_col"]}
    return {
        "seq_length": {column: {"min": int(length.min()), "max": int(length.max()),
                                "median": int(length.median())}
                       for column, length in lengths.items()},
        "seq_alphabet": {column: sorted(set("".join(table[column])))
                         for column in entry["seq_col"]},
        "labels": labels,
        "dataset_size": len(table),
        "class_ratio": class_ratio,
        "all_columns": list(table.columns),
        "dataset_url": path.as_uri(),
        "sha256": sha256(path),
    }


@contextmanager
def locked(folder):
    """Holds a lock on the collection's folder, so that two builds don't write
    the same metadata file at the same time: one would lose the other's entry."""
    with open(folder / ".build.lock", "a") as handle:
        if fcntl:
            fcntl.flock(handle, fcntl.LOCK_EX)
        yield


def write_metadata(collection, entry, split_metadata, folder):
    """Puts the dataset's entry into the collection's metadata file, with the
    entries of the datasets built before, after a check against the schema."""
    path = folder / f"{collection['collection']}_metadata.json"
    datasets = [other for other in (read_json(path)["datasets"] if path.is_file() else [])
                if other["dataset_name"] != entry["dataset_name"]]
    datasets.append({**entry, "split_metadata": split_metadata})
    document = {**collection,
                "datasets": sorted(datasets, key=lambda other: other["dataset_name"])}
    schema = read_json(ROOT / "schemas" / "metadata.schema.json")
    errors = [f"{'.'.join(map(str, error.absolute_path)) or 'top level'}: {error.message}"
              for error in Draft202012Validator(schema).iter_errors(document)]
    if errors:
        sys.exit("the metadata doesn't pass the schema:\n" + "\n".join(errors))
    partial = path.with_name(path.name + ".part")
    partial.write_text(json.dumps(document, indent=2) + "\n")
    partial.replace(path)
    print(f"wrote {path}")


def main():
    parser = argparse.ArgumentParser(description="Build a dataset from its recipe.")
    parser.add_argument("dataset", help="the recipe's folder in datasets/")
    name = parser.parse_args().dataset
    if not (DATASETS / name / "recipe.py").is_file():
        sys.exit(f"there is no recipe datasets/{name}/recipe.py")
    entry = read_json(DATASETS / name / "dataset.json")
    collection = read_json(DATASETS / "collection.json")

    raw_dir = data_root() / "raw" / name
    download(read_json(DATASETS / name / "source.json"), raw_dir)
    tables = run_recipe(name, raw_dir)
    check_tables(tables, entry)
    check_groups(tables, entry)
    check_split_hashes(name, tables, entry)

    folder = data_root() / collection["collection"]
    folder.mkdir(parents=True, exist_ok=True)
    split_metadata = {}
    with locked(folder):
        for split in entry["splits"]:
            path = folder / f"{name}_{split}.csv.gz"
            partial = path.with_name(path.name + ".part")
            # name: the file name that the gzip header records, not the partial's.
            table = write_split(tables[split], partial, collection["collection"], name,
                                split, entry["major_version"], name=path.name)
            partial.replace(path)
            split_metadata[split] = describe(table, entry, path)
            print(f"wrote {path}")
        write_metadata(collection, entry, split_metadata, folder)


if __name__ == "__main__":
    main()
