"""The end-to-end smoke test: the planted_gc dataset and the k-mer control,
through the build step, the embedding runner, the residual diagnostic's label
probe and the report, each as the command a participant runs. It uses a
temporary data root, so it leaves data/ alone. Run it from the repository root:

    uv run python -m shared.smoke_test
"""

import csv
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

from shared.data import ROOT

DATASET = "planted_gc"
MODEL = "kmer"
# The label's AUROC from the dataset's README: the k-mer control's, and the
# QC-feature baseline's, which the residual diagnostic fits alongside.
EXPECTED_AUROC = {MODEL: 0.93, "qc_features": 0.84}
TOLERANCE = 0.02


def main():
    collection = json.loads((ROOT / "datasets" / "collection.json").read_text())["collection"]
    with tempfile.TemporaryDirectory() as root:
        os.environ["HACKATHON_DATA"] = root
        for stage in (["shared.build", DATASET],
                      ["shared.embed", MODEL, collection, DATASET],
                      ["diagnostics.residual", MODEL, collection, DATASET],
                      ["shared.report"]):
            subprocess.run([sys.executable, "-m", *stage], cwd=ROOT, check=True)

        report = Path(root) / "report" / "results.tsv"
        print(report.read_text(), end="")
        with open(report, newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))

    aurocs = {}
    for model, expected in EXPECTED_AUROC.items():
        aurocs[model] = float(next(row["value"] for row in rows if row["model"] == model
                                   and row["quantity"] == "score" and row["metric"] == "auroc"))
        if abs(aurocs[model] - expected) > TOLERANCE:
            sys.exit(f"smoke test failed: the {model} AUROC is {aurocs[model]:.3f}, "
                     f"not {expected}")
    print("smoke test passed: AUROC "
          + ", ".join(f"{model} {auroc:.3f}" for model, auroc in aurocs.items()))


if __name__ == "__main__":
    main()
