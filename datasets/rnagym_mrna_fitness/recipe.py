"""Recipe for rnagym_mrna_fitness."""

from __future__ import annotations

import csv
import io
import zipfile
from pathlib import Path

import pandas as pd


def build(raw_dir: Path) -> dict[str, pd.DataFrame]:
    """Build the test split for RNAGym mRNA-coding fitness assays from raw_dir."""
    zip_path = Path(raw_dir) / "fitness_processed_assays.zip"
    ref_path = Path(raw_dir) / "reference_sheet_final.csv"

    target_assays: list[str] = []
    wt_by_assay: dict[str, str] = {}
    with ref_path.open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            if (row.get("RNA_TYPE") or "").strip() == "mRNA-coding":
                dms_id = (row.get("DMS_ID") or "").strip()
                if dms_id:
                    target_assays.append(dms_id)
                    wt_by_assay[dms_id] = (row.get("RAW_CONSTRUCT_SEQ") or "").strip()

    rows: list[dict[str, object]] = []
    with zipfile.ZipFile(zip_path) as zf:
        for dms_id in target_assays:
            member = f"assays/{dms_id}.csv"
            with zf.open(member) as raw_member:
                text_stream = io.TextIOWrapper(raw_member, encoding="utf-8", newline="")
                for row in csv.DictReader(text_stream):
                    seq = (row.get("sequence") or "").strip()
                    score_raw = (row.get("DMS_score") or "").strip()
                    mutant = (row.get("mutant") or "").strip()
                    if not seq or not score_raw:
                        continue
                    rows.append(
                        {
                            "sequence": seq,
                            "DMS_score": float(score_raw),
                            "assay_id": dms_id,
                            "mutant": mutant,
                            "wt_seq": wt_by_assay.get(dms_id, ""),
                        }
                    )

    test_df = pd.DataFrame(rows, columns=["sequence", "DMS_score", "assay_id", "mutant", "wt_seq"])
    return {"test": test_df}
