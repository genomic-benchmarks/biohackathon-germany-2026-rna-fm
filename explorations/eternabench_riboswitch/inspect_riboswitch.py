"""Download a pinned source table and inspect it without changing the data."""

from collections import Counter
import hashlib
import io
import json
import math
from pathlib import Path
import urllib.request
import zipfile

COMMIT = "3f68978c357f1158d681df59ee7a9d5b9bd2a4f2"
FILENAME = "EternaBench_Riboswitch_Filtered_23May2022.json.zip"
URL = f"https://raw.githubusercontent.com/eternagame/EternaBench/{COMMIT}/data/{FILENAME}"
ROOT = Path(__file__).resolve().parents[2] / "data" / "inspection" / "eternabench_riboswitch"


def missing(value):
    return value is None or (isinstance(value, float) and math.isnan(value))


def main():
    raw = ROOT.parents[1] / "raw" / "eternabench_riboswitch" / FILENAME
    raw.parent.mkdir(parents=True, exist_ok=True)
    if not raw.exists():
        with urllib.request.urlopen(URL, timeout=60) as response:
            raw.write_bytes(response.read())
    payload = raw.read_bytes()
    with zipfile.ZipFile(io.BytesIO(payload)) as archive:
        members = [name for name in archive.namelist() if not name.endswith("/")]
        if len(members) != 1:
            raise ValueError(f"Expected one table, found {members}")
        table = json.loads(archive.read(members[0]))

    # The JSON stores a dictionary of columns, each mapping row keys to values.
    keys = list(table["sequence"])
    rows = [{column: values.get(key) for column, values in table.items()} for key in keys]
    sequences = [row["sequence"] for row in rows]
    targets = [row["log_AR"] for row in rows if not missing(row["log_AR"])]
    selected = ["sequence", "Activation Ratio", "log_AR", "Dataset", "ligand", "switch"]
    examples = []
    seen = set()
    for row in rows:
        if row["Dataset"] not in seen:
            examples.append({column: row.get(column) for column in selected})
            seen.add(row["Dataset"])
        if len(examples) == 3:
            break
    summary = {
        "source_url": URL,
        "source_commit": COMMIT,
        "sha256": hashlib.sha256(payload).hexdigest(),
        "download_bytes": len(payload),
        "archive_member": members[0],
        "row_count": len(rows),
        "column_count": len(table),
        "columns": {
            column: {
                "types": dict(Counter(type(row[column]).__name__ for row in rows)),
                "missing": sum(missing(row[column]) for row in rows),
            }
            for column in table
        },
        "sequence_lengths": {"min": min(map(len, sequences)), "max": max(map(len, sequences))},
        "alphabet": sorted(set("".join(sequences))),
        "duplicate_sequence_rows": len(sequences) - len(set(sequences)),
        "log_AR_range": {"min": min(targets), "max": max(targets)},
        "log_AR_matches_ln_ratio": all(
            not missing(row["Activation Ratio"])
            and row["Activation Ratio"] > 0
            and not missing(row["log_AR"])
            and math.isclose(row["log_AR"], math.log(row["Activation Ratio"]), abs_tol=1e-8)
            for row in rows
        ),
        "libraries": dict(Counter(row["Dataset"] for row in rows)),
        "ligands": dict(Counter(row["ligand"] for row in rows)),
        "switch_types": dict(Counter(row["switch"] for row in rows)),
        "examples": examples,
    }
    ROOT.mkdir(parents=True, exist_ok=True)
    report = ROOT / "riboswitch_summary.json"
    report.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
